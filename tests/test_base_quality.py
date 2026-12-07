#!/usr/bin/env python3
"""Synthetic input contracts for native Phred+33 window filtering."""
import gzip
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

BIN = Path(sys.argv.pop(1)).resolve()
BASELINE = os.environ.get('KSSD3A_QUALITY_BASELINE')


def fastq(records, masked=False, threshold=20):
    return ''.join(f'@r{i}\n' +
                   (''.join(b if ord(q) - 33 >= threshold else 'N'
                            for b, q in zip(s, qual)) if masked else s) +
                   '\n+\n' + ('I' * len(s) if masked else qual) + '\n'
                   for i, (s, qual) in enumerate(records))


class BaseQuality(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='base-quality-')
        self.root = Path(self.tmp.name)
        self.serial = 0
        rng = random.Random(20261123)
        self.records = []
        for i in range(120):
            length = (32, 150, 300, 3)[i % 4]
            seq = ''.join(rng.choices('ACGT', k=length))
            qual = ['5'] * length  # Exactly Q20, not merely greater than Q20.
            if i % 3:
                qual[i % length] = '4'  # Q19 in a context or object position.
            if i % 5 == 0:
                qual[0] = '@'  # Valid Q31; must never be interpreted as a header.
            self.records.extend([(seq, ''.join(qual))] * (2 + i % 4))
        self.reads = self.root / 'reads.fq'
        self.masked = self.root / 'masked.fq'
        self.reads.write_text(fastq(self.records))
        self.masked.write_text(fastq(self.records, masked=True))

    def tearDown(self):
        self.tmp.cleanup()

    def cli(self, args, expect=0, stdin=None, binary=BIN):
        proc = subprocess.run([str(binary), *map(str, args)], input=stdin,
                              text=True, capture_output=True, timeout=90,
                              env=dict(os.environ, OMP_NUM_THREADS='2'))
        self.assertEqual(proc.returncode, expect, proc.stdout + proc.stderr)
        return proc

    def sketch(self, flags=(), paths=None, stdin=None, binary=BIN):
        self.serial += 1
        out = self.root / f'out{self.serial}'
        self.cli(['sketch', '-f0', '-p1', '-A', *flags, '-o', out,
                  *(paths if paths is not None else [self.reads])], stdin=stdin, binary=binary)
        return out

    def payload(self, out):
        return {name: (out / name).read_bytes() for name in
                ('comblco', 'comblco.index', 'comblco.a', 'comblco.position', 'lcofiles.qc')
                if (out / name).exists()}

    def test_mask_oracle_patterns_folds_and_threads(self):
        for flags in ([], ['-f4'], ['-C8', '-I1'], ['--conflict'], ['-n4'],
                      ['--readsQC'], ['--readsQC-ordered']):
            expected = self.payload(self.sketch(flags, [self.masked]))
            for threads in (1, 2, 4):
                with self.subTest(flags=flags, threads=threads):
                    got = self.sketch([*flags, '-Q20', f'-p{threads}'])
                    self.assertEqual(self.payload(got), expected)

    def test_stream_and_gzip_paths(self):
        zipped = self.root / 'reads.fq.gz'
        zipped.write_bytes(gzip.compress(self.reads.read_bytes(), mtime=0))
        expected = self.payload(self.sketch(paths=[self.masked]))
        for threads in (1, 2):
            for flags, paths, stdin in (([], [zipped], None),
                                        ([], ['-'], self.reads.read_text()),
                                        (['--pipecmd', 'cat {}'], [self.reads], None)):
                got = self.sketch(['-Q20', f'-p{threads}', *flags], paths, stdin)
                self.assertEqual(self.payload(got), expected)

    def test_multifile_asone_and_separate(self):
        for flags in ([], ['--asone']):
            expected = self.payload(self.sketch(flags, [self.masked, self.masked]))
            for threads in (2, 4):
                got = self.sketch([*flags, '-Q20', f'-p{threads}'], [self.reads, self.reads])
                self.assertEqual(self.payload(got), expected)
        out = self.sketch(['-Q20', '--separate'])
        self.assertEqual(self.payload(out / self.reads.name),
                         self.payload(self.sketch(paths=[self.masked])))

    def test_position_coordinates_and_asone_offsets(self):
        for asone in ([], ['--asone']):
            expected = self.payload(self.sketch(['--position', *asone], [self.masked] * 2))
            for threads in (1, 2, 4):
                got = self.sketch(['--position', '-Q20', f'-p{threads}', *asone], [self.reads] * 2)
                self.assertEqual(self.payload(got), expected)

    def test_all_high_and_disabled_are_identical(self):
        high = self.root / 'high.fq'
        high.write_text(fastq([(s, '~' * len(s)) for s, _ in self.records]))
        for path in (self.reads, high):
            for threads in (1, 2):
                expected = self.payload(self.sketch([f'-p{threads}'], [path]))
                self.assertEqual(self.payload(self.sketch(['-Q0', f'-p{threads}'], [path])), expected)
                if path == high:
                    self.assertEqual(self.payload(self.sketch(['-Q93', f'-p{threads}'], [path])), expected)

    @unittest.skipUnless(BASELINE, 'optional pre-change binary comparison')
    def test_prechange_binary_output(self):
        for suffix in ('.fq', '.fq.gz'):
            path = self.root / ('compat' + suffix)
            data = fastq([(s, 'I' * len(s)) for s, _ in self.records]).encode()
            path.write_bytes(gzip.compress(data, mtime=0) if suffix.endswith('gz') else data)
            for flags in ([], ['-p2'], ['--readsQC-ordered'], ['--position'], ['--conflict', '-f4']):
                expected = self.payload(self.sketch(flags, [path], binary=BASELINE))
                self.assertEqual(self.payload(self.sketch(flags, [path])), expected)
                self.assertEqual(self.payload(self.sketch([*flags, '-Q20'], [path])), expected)

    def test_fasta_unchanged(self):
        fasta = self.root / 'reads.fa'
        fasta.write_text(''.join(f'>r{i}\n{s}\n' for i, (s, _) in enumerate(self.records)))
        for flags in ([], ['-p2'], ['--position']):
            self.assertEqual(self.payload(self.sketch([*flags, '-Q20'], [fasta])),
                             self.payload(self.sketch(flags, [fasta])))

    def test_wrapped_crlf_and_no_final_newline(self):
        expected = self.payload(self.sketch(paths=[self.masked]))
        wrapped = ''.join(f'@r{i}\n{s[:2]}\n{s[2:]}\n+\n{q[:2]}\n{q[2:]}\n'
                          for i, (s, q) in enumerate(self.records))
        for data in (self.reads.read_text().rstrip('\n'), self.reads.read_text().replace('\n', '\r\n'), wrapped):
            path = self.root / 'unusual.fq'
            path.write_bytes(data.encode())
            for threads in (1, 2):
                got = self.sketch(['-Q20', f'-p{threads}'], [path])
                self.assertEqual(self.payload(got), expected)

    def test_long_read(self):
        rng = random.Random(773)
        seq = ''.join(rng.choices('ACGT', k=100001))
        quality = 'I' * 50000 + '!' + 'I' * 50000
        self.reads.write_text(fastq([(seq, quality)]))
        self.masked.write_text(fastq([(seq, quality)], masked=True))
        self.assertEqual(self.payload(self.sketch(['-Q20', '--position', '-p2'])),
                         self.payload(self.sketch(['--position'], [self.masked])))

    def test_multiple_batches(self):
        records = (self.records * 20)[:7001]
        self.masked.write_text(fastq(records, masked=True))
        zipped = self.root / 'batch.fq.gz'
        zipped.write_bytes(gzip.compress(fastq(records).encode(), mtime=0))
        for flags in ([], ['--position'], ['--readsQC-ordered']):
            self.assertEqual(self.payload(self.sketch(['-Q20', '-p2', *flags], [zipped])),
                             self.payload(self.sketch(flags, [self.masked])))

    def test_raw_dedup(self):
        flags = ['--dedup', '0.001']
        self.assertEqual(self.payload(self.sketch(['-Q20', *flags])),
                         self.payload(self.sketch(flags, [self.masked])))

    def test_empty_and_all_filtered(self):
        self.reads.write_text('')
        for threads in (1, 2):
            out = self.sketch(['-Q20', f'-p{threads}'])
            self.assertEqual((out / 'comblco').read_bytes(), b'')
        self.reads.write_text(fastq([(s, '!' * len(s)) for s, _ in self.records]))
        out = self.sketch(['-Q1', '--position'])
        self.assertEqual((out / 'comblco').read_bytes(), b'')

    def test_quality_before_count_and_conflict(self):
        seq = self.records[0][0]
        alt = seq[:2] + ('A' if seq[2] != 'A' else 'C') + seq[3:]
        self.reads.write_text(fastq([(seq, 'I' * 32)] * 4 + [(alt, 'II!' + 'I' * 29)] * 20))
        self.masked.write_text(fastq([(seq, 'I' * 32)] * 4))
        out = self.sketch(['-Q20', '-n4'])
        self.assertEqual(self.payload(out), self.payload(self.sketch(['-n4'], [self.masked])))
        self.assertEqual(len((out / 'comblco').read_bytes()), 8)

    def test_invalid_threshold_and_modes(self):
        for value in ('-1', '94', 'abc', '20.5'):
            self.cli(['sketch', '--min-quality', value, self.reads], expect=64)
        for mode in ('--sketchQC', '--splitmfa', '--psketch'):
            self.cli(['sketch', '-Q20', mode, self.reads], expect=64)

    def test_invalid_or_truncated_quality_fails(self):
        seq = self.records[0][0]
        for data in (f'@r\n{seq}\n+\nIII\n', f'@r\n{seq}\n+\n',
                     f'@r\n{seq}\n', f'@r\n{seq}\n+\n' + ' ' * 32 + '\n',
                     f'@r\n{seq}\n+\n' + '\x7f' * 32 + '\n'):
            for compressed in (False, True):
                path = self.root / ('bad.fq.gz' if compressed else 'bad.fq')
                path.write_bytes(gzip.compress(data.encode(), mtime=0) if compressed else data.encode())
                for threads in (1, 2):
                    self.cli(['sketch', '-Q20', f'-p{threads}', '-o', self.root / 'bad_out', path], expect=2)


if __name__ == '__main__':
    unittest.main()
