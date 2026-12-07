#!/usr/bin/env python3
"""Check CLI examples and completion against the binary shipped with them."""
import re
import csv
import gzip
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

binary = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parents[1]
documents = [root / 'README.md', root / 'docs/kssd3a_user_manual.md',
             root / 'docs/quickstart.md', root / 'docs/workflows.md']
help_options = {}
for command in ('sketch', 'ani', 'matrix', 'set', 'place', 'composite'):
    text = subprocess.check_output([str(binary), command, '--help'], text=True)
    help_options[command] = set(re.findall(r'--[A-Za-z][A-Za-z0-9_-]*', text))
checked = 0
for doc in documents:
    for block in re.findall(r'```bash\n(.*?)```', doc.read_text(), re.S):
        for line in block.replace('\\\n', ' ').splitlines():
            if line.lstrip().startswith('#') or 'kssd3a' not in line:
                continue
            words = shlex.split(line, comments=True)
            for i, word in enumerate(words[:-1]):
                if Path(word).name != 'kssd3a' or words[i + 1] not in help_options:
                    continue
                command = words[i + 1]
                for token in words[i + 2:]:
                    if token in ('|', '&&', ';'): break
                    if token.startswith('--'):
                        option = token.split('=')[0]
                        assert option in help_options[command], f'{doc}: unknown {command} option {option}'
                if command == 'ani' and any('ani_matrix.tsv' in w for w in words):
                    assert ('--values' in words and words[words.index('--values') + 1] == 'ani') or '-1' in words, f'{doc}: ANI matrix example needs ANI values'
                checked += 1

completion = root / 'etc/kssd3a.bash'
def complete(command, previous, current):
    script = 'source "$1"\nCOMP_WORDS=("$2" "$3" "$4" "$5")\nCOMP_CWORD=3\n_kssd3a\nprintf "%s\\n" "${COMPREPLY[@]}"'
    return subprocess.check_output(['bash', '-c', script, 'completion', str(completion),
                                    str(binary), command, previous, current], text=True).splitlines()
for command in ('ani', 'matrix', 'sketch'):
    assert 'p_dist' in complete(command, '--metric', '')
assert '--estimate-coverage' in complete('ani', '', '--estimate')
assert '--unique-ctx' in complete('ani', '', '--unique')
assert '--unique-ctx-report' in complete('ani', '', '--unique')
assert '--query-sketch-list' in complete('matrix', '', '--query-sketch')
assert '--separate' in complete('sketch', '', '--separ')
assert '--readsQC-ordered' in complete('sketch', '', '--readsQC')
assert '--min-quality' in complete('sketch', '', '--min-qual')
assert 'ani' in complete('ani', '--values', '')
print(f'PASS: {checked} documented commands checked against help; completion checks passed.')

# Run the task guide verbatim with two distinct samples, not two mates posed as a pair.
with tempfile.TemporaryDirectory(prefix='kssd3a-user-guide-') as td:
    work = Path(td)
    data = root / 'examples/data'
    (work / 'examples').symlink_to(root / 'examples', target_is_directory=True)
    (work / 'assemblies').mkdir()
    reads = work / 'reads'
    reads.mkdir()
    for sample, filename in [('A', 'query.fa'), ('B', 'reference.fa')]:
        fasta = data / filename
        (work / f'{sample}.fasta').symlink_to(fasta)
        (work / 'assemblies' / f'{sample}.fna').symlink_to(fasta)
        seq = ''.join(line for line in fasta.read_text().splitlines() if not line.startswith('>'))
        with gzip.open(reads / f'{sample}.fastq.gz', 'wt') as out:
            for pos in range(0, len(seq) - 199, 10):
                out.write(f'@{sample}_{pos}\n{seq[pos:pos+200]}\n+\n' + 'I' * 200 + '\n')
    for mate in ('R1', 'R2'):
        (reads / f'A_{mate}.fq.gz').write_bytes(gzip.compress((data / f'reads_{mate}.fq').read_bytes()))
    guide = (root / 'docs/workflows.md').read_text()
    examples = 0
    for block in re.findall(r'```bash\n(.*?)```', guide, re.S):
        for line in block.replace('\\\n', ' ').splitlines():
            words = shlex.split(line, comments=True)
            if not words or words[0] != 'kssd3a':
                continue
            args = []
            for word in words[1:]:
                args.extend(sorted(str(p.relative_to(work)) for p in work.glob(word)) if '*' in word else [word])
            result = subprocess.run([binary, *args], cwd=work, text=True, capture_output=True,
                                    timeout=60, env=dict(os.environ, OMP_NUM_THREADS='2'))
            assert result.returncode == 0, (line, result.stderr)
            if 'examples/data/reference.fa' in args:
                first, = csv.DictReader(result.stdout.splitlines(), delimiter='\t')
                assert first['ANI'] == '0.999067' and first['XnY_ctx'] == '8073', first
            examples += 1
    def rows(filename):
        with (work / filename).open() as f:
            return list(csv.DictReader(f, delimiter='\t'))
    assert len(rows('pair.tsv')) == 1 and len(rows('assembly_pairs.tsv')) == 4
    matrix = rows('ani_matrix.tsv')
    assert len(matrix) == 2 and len(matrix[0]) == 3
    for row in matrix:
        label, *samples = row
        assert float(row[row[label]]) == 1.0
        assert all(0.95 < float(row[s]) <= 1.0 for s in samples)
    assert rows('reference_matches.tsv') and 'Estimated_depth' in rows('coverage.tsv')[0]
    assert 0 < float(rows('read_ani.tsv')[0]['ANI']) <= 1
    direct, = rows('snps.tsv')
    saved, = rows('snps_f4.tsv')
    for key in ('estimated_snps', 'snp_distance', 'snp_identity_proxy'):
        assert direct[key] == saved[key] and float(direct[key]) >= 0, (key, direct, saved)
    assert (work / 'representatives' / 'lcofiles.stat').is_file()
    print(f'PASS: ran {examples} user-guide commands and checked their outputs.')
