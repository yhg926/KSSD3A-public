#!/usr/bin/env python3
"""Small artificial count/conflict fixtures; no biological data required."""
from collections import defaultdict
import gzip
import os
from pathlib import Path
import random
import re
import struct
import subprocess
import sys
import tempfile
import unittest

BIN = Path(sys.argv.pop(1)).resolve()
PROTOTYPE = os.environ.get('KSSD3A_QC_TEST_PROTOTYPE')


def words(path, width):
    return [x[0] for x in struct.iter_unpack('<' + width, path.read_bytes())]


class OrderedQC(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ordered-qc-test-')
        self.root = Path(self.tmp.name)
        self.serial = 0
        rng = random.Random(731)
        seqs = [''.join(rng.choices('ACGT', k=32)) for _ in range(1000)]
        entries = [(seq, 18 + i % 5) for i, seq in enumerate(seqs)]
        # Position 2 is an object position in the default 32-base pattern.
        for i, count in enumerate((1, 20, 200)):
            seq = seqs[i]
            alt = seq[:2] + ('A' if seq[2] != 'A' else 'C') + seq[3:]
            entries.append((alt, count))
        self.fastq = self.root / 'reads.fq'
        self.fastq.write_text(''.join(
            f'@r{i}_{j}\n{seq}\n+\n{"I" * len(seq)}\n'
            for i, (seq, count) in enumerate(entries) for j in range(count)))

    def tearDown(self):
        self.tmp.cleanup()

    def run_cli(self, args, expect=0, binary=BIN, env=None, stdin=None):
        environ = dict(os.environ, OMP_NUM_THREADS='2')
        environ.pop('KSSD3A_EXPERIMENT_ORDERED_QC', None)
        if env:
            environ.update(env)
        proc = subprocess.run([str(binary), *map(str, args)], input=stdin,
                              capture_output=True, text=True, timeout=90, env=environ)
        self.assertEqual(proc.returncode, expect, proc.stdout + proc.stderr)
        return proc

    def sketch(self, options=(), inputs=None, binary=BIN, env=None, stdin=None):
        self.serial += 1
        dest = self.root / f'out{self.serial}'
        proc = self.run_cli(['sketch', '-f0', '-p2', *options, '-o', dest,
                             *(inputs if inputs is not None else [self.fastq])],
                            binary=binary, env=env, stdin=stdin)
        return dest, proc

    def payload(self, dest):
        return dict(zip(words(dest / 'comblco', 'Q'), words(dest / 'comblco.a', 'I')))

    def qc(self, dest):
        return struct.unpack('<4I', (dest / 'lcofiles.qc').read_bytes())

    def oracle(self, raw, lower, upper, ordered, obj_bits=20):
        groups = defaultdict(list)
        for key, count in raw.items():
            if count >= lower and (ordered or not upper or count <= upper):
                groups[key >> obj_bits].append((key, count))
        return {key: count for group in groups.values() if len(group) == 1
                for key, count in group if not upper or count <= upper}

    def test_order_and_unchanged_bounds(self):
        raw, _ = self.sketch(['-A', '--conflict'])
        old, _ = self.sketch(['-A', '--readsQC'])
        new, proc = self.sketch(['-A', '--readsQC-ordered'])
        flags, lower, upper, mode = self.qc(new)
        self.assertEqual(flags, 7)
        self.assertEqual(self.qc(old), (3, lower, upper, mode))
        self.assertGreater(lower, 1)
        self.assertLess(upper, 200)
        data = self.payload(raw)
        self.assertEqual(self.payload(old), self.oracle(data, lower, upper, False))
        self.assertEqual(self.payload(new), self.oracle(data, lower, upper, True))
        self.assertLess(len(self.payload(new)), len(self.payload(old)))
        self.assertIn('lower -> conflict removal -> upper', proc.stderr)

    def test_abundance_optional_and_option_order(self):
        expected, _ = self.sketch(['-A', '--readsQC-ordered'])
        for flags in (['--readsQC-ordered'], ['--readsQC', '--readsQC-ordered'],
                      ['--readsQC-ordered', '--readsQC']):
            got, _ = self.sketch(flags)
            self.assertFalse((got / 'comblco.a').exists())
            for name in ('comblco', 'comblco.index', 'lcofiles.qc'):
                self.assertEqual((got / name).read_bytes(), (expected / name).read_bytes())

    def test_per_file_and_intrafile_threads(self):
        expected, _ = self.sketch(['-A', '--readsQC-ordered', '-p1'])
        got, _ = self.sketch(['-A', '--readsQC-ordered', '-p2'], [self.fastq, self.fastq])
        self.assertEqual((got / 'comblco').read_bytes(), (expected / 'comblco').read_bytes() * 2)
        self.assertEqual((got / 'comblco.a').read_bytes(), (expected / 'comblco.a').read_bytes() * 2)
        self.assertEqual((got / 'lcofiles.qc').read_bytes(), (expected / 'lcofiles.qc').read_bytes() * 2)

    def test_asone_lanes(self):
        lines = self.fastq.read_text().splitlines(keepends=True)
        lanes = [self.root / 'R1.fq', self.root / 'R2.fq']
        split = len(lines) // 8 * 4
        lanes[0].write_text(''.join(lines[:split]))
        lanes[1].write_text(''.join(lines[split:]))
        expected, _ = self.sketch(['-A', '--readsQC-ordered'])
        got, _ = self.sketch(['-A', '--readsQC-ordered', '--asone'], lanes)
        self.assertEqual(self.payload(got), self.payload(expected))
        self.assertEqual(self.qc(got), self.qc(expected))

    def test_gzip_stdin_separate_and_pipecmd(self):
        expected, _ = self.sketch(['-A', '--readsQC-ordered'])
        zipped = self.root / 'reads.fq.gz'
        zipped.write_bytes(gzip.compress(self.fastq.read_bytes(), mtime=0))
        cases = [([], [zipped], None), ([], ['-'], self.fastq.read_text()),
                 (['--pipecmd', 'cat {}'], [self.fastq], None)]
        for flags, paths, stdin in cases:
            got, _ = self.sketch(['-A', '--readsQC-ordered', *flags], paths, stdin=stdin)
            self.assertEqual(self.payload(got), self.payload(expected))
            self.assertEqual(self.qc(got), self.qc(expected))
        got, _ = self.sketch(['-A', '--readsQC-ordered', '--separate'])
        self.assertEqual(self.payload(got / self.fastq.name), self.payload(expected))

    def test_manual_pattern(self):
        flags = ['-C8', '-I1', '-A']
        raw, _ = self.sketch([*flags, '--conflict'])
        new, _ = self.sketch([*flags, '--readsQC-ordered'])
        _, lower, upper, _ = self.qc(new)
        self.assertEqual(self.payload(new), self.oracle(self.payload(raw), lower, upper, True, 2))

    def test_no_range_and_empty_output(self):
        singleton = self.root / 'single.fq'
        singleton.write_text(''.join(self.fastq.read_text().splitlines(keepends=True)[:4]))
        got, proc = self.sketch(['--readsQC-ordered', '-A'], [singleton])
        self.assertEqual(self.payload(got), {})
        self.assertEqual(self.qc(got), (4, 0, 0, 0))
        self.assertIn('insufficient count histogram', proc.stderr)
        short = self.root / 'short.fq'
        short.write_text('@short\nACG\n+\nIII\n')
        got, _ = self.sketch(['--readsQC-ordered', '-A'], [short])
        self.assertEqual(self.payload(got), {})

    def test_filters_keep_existing_threshold_semantics(self):
        raw, _ = self.sketch(['-A', '--conflict'])
        for args in (['-n20'], ['--npercentile', '0.5'], ['-n20', '--ncap', '10']):
            old, _ = self.sketch(['-A', '--readsQC', *args])
            new, proc = self.sketch(['-A', '--readsQC-ordered', *args])
            self.assertEqual(self.qc(old)[1:], self.qc(new)[1:])
            lower, upper = map(int, re.search(r'lower=(\d+) upper=(\d+)', proc.stderr).groups())
            self.assertEqual(self.payload(new), self.oracle(self.payload(raw), lower, upper, True))

    def test_invalid_combinations(self):
        for flags in (['--conflict'], ['--position'], ['--splitmfa'], ['--sketchQC'],
                      ['--dedup', '0.001'], ['--append'], ['--psmp'],
                      ['-i', str(self.root)], ['--unique-index', str(self.root)]):
            for ordered_first in (False, True):
                opts = ['--readsQC-ordered', *flags] if ordered_first else [*flags, '--readsQC-ordered']
                proc = self.run_cli(['sketch', *opts, '-o', self.root / 'invalid', self.fastq], expect=64)
                self.assertIn('--readsQC-ordered', proc.stderr)
                self.assertFalse((self.root / 'invalid').exists())

    @unittest.skipUnless(PROTOTYPE, 'optional frozen prototype parity check')
    def test_frozen_prototype_and_default_parity(self):
        for fold in (0, 4):
            for ordered in (False, True):
                old, _ = self.sketch(['-A', '--readsQC', f'-f{fold}'], binary=PROTOTYPE,
                    env={'KSSD3A_EXPERIMENT_ORDERED_QC': str(int(ordered))})
                new, _ = self.sketch(['-A', '--readsQC-ordered' if ordered else '--readsQC', f'-f{fold}'])
                for name in ('comblco', 'comblco.index', 'comblco.a'):
                    self.assertEqual((old / name).read_bytes(), (new / name).read_bytes())
                header = struct.Struct('<I??2x6i')
                old_stat = (old / 'lcofiles.stat').read_bytes()
                new_stat = (new / 'lcofiles.stat').read_bytes()
                self.assertEqual(header.unpack_from(old_stat), header.unpack_from(new_stat))
                # Fixed-width names have unspecified trailing padding in the old writer.
                self.assertEqual(old_stat[header.size:].split(b'\0', 1)[0],
                                 new_stat[header.size:].split(b'\0', 1)[0])
                self.assertEqual(self.qc(new), (self.qc(old)[0] | (4 if ordered else 0), *self.qc(old)[1:]))


if __name__ == '__main__':
    unittest.main()
