# KSSD3A user guide: choose an analysis

Start with the files you have and the result you need. A *sketch* is a directory
that stores a compact representation of a sample. For a single assembly pair you
can skip the sketch step; for repeated comparisons, build each sketch once.

| I have... | I want... | Start here |
| --- | --- | --- |
| Two assemblies (FASTA) | One average nucleotide identity (ANI) estimate | [Compare two assemblies](#1-compare-two-assemblies) |
| A collection of assemblies or metagenome-assembled genomes (MAGs) | An all-against-all ANI matrix | [Build an ANI matrix](#2-build-an-ani-matrix) |
| DNA or RNA reads and reference assemblies | Matches to references, with evidence for each match | [Search reads against assemblies](#3-search-reads-against-assemblies) |
| Reads from two samples, no assembled reference | Identity over shared sequence | [Compare two read samples](#4-compare-two-read-samples) |
| Reads from two closely related samples | An estimated SNP count and its identity proxy | [Estimate SNP differences](#5-estimate-snp-differences-between-read-samples) |
| Near-duplicate assemblies | A reviewed set of representatives | [Select representatives](#6-select-representatives-without-changing-the-originals) |

## Try it on bundled data

From the repository root, with the [native program built](quickstart.md#build):

```bash
export PATH="$PWD/bin:$PATH"
kssd3a ani --DimRdcFold 0 examples/data/reference.fa examples/data/query.fa
```

In the output row, `ANI = 0.999067` means **99.9067% estimated identity**;
`XnY_ctx = 8073` means 8,073 shared contexts supported the comparison, not 8,073
aligned bases. This tiny software example uses no sketch subsampling. The
commands below use filenames for **your own data**. Run them in a working
directory where the output names are new; compressed FASTQ is supported.

## 1. Compare two assemblies

For one pair, give the two FASTA files directly. No reference database is needed:

```bash
kssd3a ani -o pair.tsv A.fasta B.fasta
```

Read the `ANI`, `Qry_align_fraction` and `Ref_align_fraction` columns together.
For example, a high ANI with a large query fraction and small reference fraction
can mean that a short assembly closely matches only part of a longer one.
It does not mean that the full genomes are nearly identical. A header without a
data row means no match was reported, not zero identity.

## 2. Build an ANI matrix

Put one assembly per FASTA file in `assemblies/`. The default pattern (`-T`)
and `-f8` retain about one in 256 eligible contexts, the assembly setting used
in the manuscript. The first command builds the collection; reuse it for both
outputs:

```bash
kssd3a sketch -T -f8 -o refs assemblies/*.fna
kssd3a ani -q refs --metric best --format matrix --values ani --exception 2 -o ani_matrix.tsv
kssd3a ani -r refs -q refs --metric best --format detail -o assembly_pairs.tsv
```

The matrix contains ANI **fractions**, with 1 on the diagonal. Here `-1`
marks insufficient evidence; exclude it from averages. Without `--values ani`,
matrix output contains **distances** instead. Use the detail table to inspect
overlap and the estimator selected for each reported pair.

## 3. Search reads against assemblies

Build `refs` as above. Index it once. For paired-end Illumina reads, the two mates
belong to **one** sample, so pass them together with `--asone`. For single-file
ONT reads, replace both mate paths with the one FASTQ. Do not combine unrelated
samples with `--asone`.

```bash
kssd3a sketch -i refs
kssd3a sketch -T -f8 --asone --sample-name sample_A --conflict -A \
  -o A.query reads/A_R1.fq.gz reads/A_R2.fq.gz
kssd3a ani -r refs --qraw A.query --unique-ctx \
  --anicut 0.95 --afcut 0.01 --ctxcut 3 -o reference_matches.tsv
```

`--qraw` identifies the query as reads, even when you pass a saved sketch.
`--unique-ctx` uses contexts unique to a reference within this collection when
their matches cover at least 5% of its full context count; otherwise it uses all
matched contexts. The three cutoffs above report matches with at least 95% ANI,
at least 1% alignment fraction on either side, and at least three shared contexts.
They are reporting choices, not a universal species definition.

**For RNA:** high ANI can be supported by expressed genes even if most of a
genome was not observed. To inspect a best available match *before* the
species-reporting filters, repeat the comparison with `--anicut 0 --afcut 0 --ctxcut 1`.
A nearest match is not proof the source species is in the database.

**For DNA coverage or depth:** reuse the query sketch above, which stores counts
(`-A`), and request the extra columns:

```bash
kssd3a ani -r refs --qraw A.query --unique-ctx --estimate-coverage \
  --anicut 0.95 --afcut 0.01 --ctxcut 3 -o coverage.tsv
```

These are estimates; neither alignment fraction nor ANI alone is sequencing depth.

## 4. Compare two read samples

No assembled reference is needed. Here `-r` means **sample A's sketch** and
`--qraw` means **sample B's read sketch**. This example uses the ordinary
read ANI settings from the manuscript: keep competing objects, require eight
observations per k-mer and use the same fold on both samples.

```bash
kssd3a sketch -T -f4 --asone --sample-name A -A --conflict -n8 -o A.ani reads/A.fastq.gz
kssd3a sketch -T -f4 --asone --sample-name B -A --conflict -n8 -o B.ani reads/B.fastq.gz
kssd3a ani -r A.ani --qraw B.ani --metric ctx-naive \
  --afcut 0 --anicut 0 --ctxcut 1 -o read_ani.tsv
```

Read `ANI` for ordinary read-to-read identity. These relaxed cutoffs expose
weakly supported rows for inspection; check `XnY_ctx` and both alignment
fractions before interpreting a high value. Use section 5, not ANI multiplied
by genome length, when you need a SNP count.

## 5. Estimate SNP differences between read samples

For a single pair of single-end libraries, start directly from FASTQs:

```bash
kssd3a ani --estimate-snps -f4 -r reads/A.fastq.gz --qraw reads/B.fastq.gz -o snps.tsv
```

For many pairs, sketch each sample once. This is the manuscript SNP workflow:

```bash
kssd3a sketch --snp-quick -f4 --asone -o A.snp4 reads/A.fastq.gz
kssd3a sketch --snp-quick -f4 --asone -o B.snp4 reads/B.fastq.gz
kssd3a ani --estimate-snps -r A.snp4 -q B.snp4 -o snps_f4.tsv
```

For paired-end data, replace each sample's single FASTQ with its two mate paths
on its own sketch command. Keep the original FASTQs at accessible paths: some
pairs require additional read evidence. To test **no sketch subsampling**, use
`-f0` for **both** sketches, give them new output directories, then run the same
comparison. Do not add the ordinary ANI filters (`-n8` or `--readsQC`) to
`--snp-quick`. If the reads will be unavailable later, the separate experimental
`--snp-cache` workflow prepares self-contained caches; use a cache on both sides.

| Output column | What it answers |
| --- | --- |
| `estimated_snps` | How many substitutions differ between the samples? An estimate, possibly fractional, not a list of variant positions. |
| `snp_distance` | What is the estimated substitution rate over the comparable evidence? |
| `snp_identity_proxy` | What identity fraction corresponds to that rate? Where defined, this is `1 - snp_distance`, not ordinary read ANI. |

A count of zero and an unavailable estimate (`NA`) are different. A count can
also be reported when the rate cannot. For closely related isolates, the count
can distinguish pairs whose ANI rounds to the same percentage. It cannot by
itself establish transmission or its direction.

## 6. Select representatives without changing the originals

Using the assembly sketches in `refs` from section 2, write a plan first:

```bash
kssd3a matrix --format dedup-plan --metric ctx-naive --cut 0.001 \
  --keep-out keep.txt --remove-out remove.txt -o plan.tsv refs
```

Inspect `plan.tsv`, `keep.txt` and `remove.txt`. Here `0.001` is an example
**distance** cutoff, not an ANI value or a universal definition of a duplicate.
When you agree with the selection, write a **new** sketch:

```bash
kssd3a sketch --keep keep.txt -o representatives refs
```

## When a result is missing or surprising

- **The detail table has only a header:** check that the files represent the
  intended samples and the sketches use the same fold and pattern. Reporting
  cutoffs can hide matches; relaxing them for inspection does not create evidence.
- **The SNP command rejects a sketch:** ordinary ANI sketches and SNP quick
  sketches are not interchangeable. Build both samples with the same SNP option
  and fold. For quick sketches, also check that the original FASTQs have not moved.
- **What does `-f` mean here?** On `sketch` it controls context sampling.
  On ordinary `ani` it means the minimum alignment fraction; write `--afcut`
  to avoid ambiguity. On `ani --estimate-snps` it denotes the SNP sketch fold.

## Which settings correspond to the manuscript?

| Analysis | Settings to use | What changes between comparisons |
| --- | --- | --- |
| Fig. 2: assemblies | Section 2: `-T -f8`, `--metric best`. | Accuracy panels use their stated reporting filters and pair sets; the example uses ordinary reporting defaults. |
| Fig. 3: DNA or RNA reads against assemblies | Section 3: `-T -f8`, indexed references, `--qraw --unique-ctx`. | Continuous estimates are scored before species-reporting filters; reported species matches use the three cutoffs shown. The assembly-only control uses `ctx-naive`, not `best`. |
| Fig. 4a: read identity | Section 4 for ordinary ANI; section 5 for SNP identity proxy. | These are different columns. The supplementary ordinary ANI QC condition uses `-n4 --readsQC` instead of `-n8`; it is not a SNP setting. |
| Fig. 4b-d: count, read yield and cost | Section 5: `--snp-quick` at matching `-f0` or `-f4`, followed by `ani --estimate-snps`. | The low-SNP benchmark selects pairs by **reference** SNP count only for scoring. The 20, 50, 100 and 200 Mb analyses change the input reads per sample, not the sketch fold. Time each sample's sketch construction separately from pair comparison. |

These recipes describe the analyses, not the original data or historical software
releases. Record `kssd3a --version`, the input file and sample names, fold and
reporting thresholds alongside each output. For all option definitions see the
[CLI reference](kssd3a_user_manual.md). For a self-contained worked example with
output checks see the [quickstart](quickstart.md).
