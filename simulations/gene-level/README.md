## Usage

```bash
./01-pick-variant.py --outdir results-wfmash-comparison       # plan.tsv, .realised.tsv
./02-run-tools.sh    --outdir results-wfmash-comparison -t 1  # <variant>/: qry.fa, aln.paf, ref.gs, roll.tsv, resources.tsv
./03-gene-truth.py   --outdir results-wfmash-comparison       # <variant>/genes.tsv
./04-join.py         --outdir results-wfmash-comparison       # <variant>/genes-joined.tsv, genome.tsv
./05-collect.py      --outdir results-wfmash-comparison       # genome-all.tsv, resources-all.tsv, genes-joined-all.tsv
./06-evaluate.py     --outdir results-wfmash-comparison       # metrics.tsv
```

You can find the raw results and alignments on Dryad, download, and decompress it into this directory `./results-wfmash-comparison`.
