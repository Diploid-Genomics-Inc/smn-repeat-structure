# The SMN region's large-scale repeat structure against the SMN gene sequence (HPRC release 2)

**[Interactive companion page](https://diploid-genomics-inc.github.io/smn-repeat-structure/)** ·
**[Manuscript (PDF)](note/note.pdf)** ·
[Methods note: choosing the bundle scale](https://diploid-genomics-inc.github.io/smn-repeat-structure/bundle_scale.html)
· [What the study found](#what-the-study-found) · [Context](#context) · [About this release](#about-this-release)

In this repository I share a study of the SMN region, the locus behind spinal muscular atrophy, with the code, the
result tables and the figures behind its manuscript, *SMN1 lineages on a mirrored repeat* (`note/note.pdf`, built
from `note/note.tex` and `note/supplement.tex`). I share it because the results are scientifically interesting.

The study reads the SMN region whole in the resolved haplotype assemblies of HPRC release 2, decomposes each
haplotype's window into large repeat units, and compares that structure with the sequence of the SMN copies.

- Manuscript: `note/note.pdf` - main text, then the supplementary sections S1-S16.
- Every number the manuscript states is computed by `scripts/40_numbers.py` and inserted as a LaTeX macro
  (`note/numbers.tex`); `note/numbers.json` records, for each number, the line of code and the files it was read
  from, and `results/ledger.tsv` states the finding each result file supports.

## What the study found

Across the 438 haplotypes that hold the SMN region on one contig, four findings stand out:

- **A mirrored repeat.** On 270 of the 434 haplotypes with repeat units, the region is a palindrome: a head-to-head
  inverted pair of large repeat units with one SMN copy on each arm, at mirror positions (the two copies' distances
  from the axis differ by a median of 17.9 kb). The part of each arm next to the axis, which holds its SMN copy, is
  the arm's core.
- **The X element.** The centromeric arm either carries or lacks one element, X: part of an inverted copy of the
  arm's core together with a direct copy of that part. Where X is present, it and the rest of that inverted copy
  split *NAIP*, so the haplotype holds one whole *NAIP* instead of two.
- **SMN lineages tied to the structure.** The SMN1 copies fall into two lineages, A and B; B, found almost only in
  African-ancestry haplotypes, has two sub-lineages, B1 and B2. As the centromeric copy of the palindrome, B1 lies on
  an arm without X in 42 of 45 cases (41 of 43 within African-ancestry haplotypes; Fisher p = 2.7 × 10⁻⁹), and the
  common African two-copy SMN1 allele is a head-to-head pair of B1 and B2. SMN2 shows a link too: in one band of
  arrangements, outside African ancestry, the SMN1 and SMN2 copies each belong to a clade of their own.
- **A case for how complicated repeats evolve.** Each great-ape assembly searched carries a single SMN copy and no
  large repeat in the region. Read haplotype by haplotype, with structure and sequence together, the human SMN region
  becomes a worked case for studying how a complex repeat forms and varies, and open questions, such as how a
  palindrome may shape the base changes of the genes on its arms, can be put to the data.

The manuscript gives the evidence and its limits; the
[interactive page](https://diploid-genomics-inc.github.io/smn-repeat-structure/) lets readers explore the structures directly.

## Context

Our mission at [Diploid Genomics Inc.](https://diploidgenomics.com/):

> **The future of precision medicine**
>
> Combining telomere-to-telomere phased diploid genome sequencing, advanced imaging, and clinical data into an
> AI-driven unified patient profile, transforming how early stage disease is predicted, detected, and treated.

To fulfill that mission, we are building efficient tools for analyzing genomes against a pangenome. They are built on
PANGEA, the successor to the PanGenome Research Tool Kit (PGR-TK; Chin et al. 2023, *Nat Methods*,
[doi:10.1038/s41592-023-01914-y](https://doi.org/10.1038/s41592-023-01914-y)). We share this study for two reasons:
it is scientifically interesting in its own right, and it is a showcase for PANGEA. Its repeat units come from
PANGEA's principal-bundle decomposition, which PANGEA inherits from PGR-TK. I did the first pass in one day and the
refinement in two weeks; the work continues (see "Limitations and work in progress" under
[About this release](#about-this-release)).

The SMN region has a personal pull for me. As a developer of genome assemblers, I knew it as a region that was hard
to assemble, and I have long wanted to know its repeat structure, all the more because it holds *SMN1*, a medically
important gene. I believe that understanding the structure can lead to a new view of how we analyze these genes and
the structural variation in complicated repeats at the population level.

Even with PGR-TK, the region can be tedious and puzzling to analyze. A pangenome graph of it is hard to read by eye:
finding the center of every palindrome, the axis about which the region mirrors itself, means tracing each haplotype
through the graph. With the help of an AI agent (Claude, Anthropic) in PANGEA Strata, our research environment for
AI-assisted analysis, we now have a clearer picture of the structure. The study describes every haplotype
systematically, and every number in the manuscript is computed from the data by code. The recordings below show the
region in PANGEA's tools.

<p align="center">
  <a href="https://diploid-genomics-inc.github.io/smn-repeat-structure/media/vista_session.mp4"><img src="docs/media/vista_session.png" width="35%" alt="PANGEA Vista showing a diploid genome against the HPRC haplotypes at the SMN region"></a>
  <a href="https://diploid-genomics-inc.github.io/smn-repeat-structure/media/graph_trace.mp4"><img src="docs/media/graph_trace.png" width="24%" alt="One haplotype traced through a pangenome graph of the SMN region"></a>
  <a href="https://diploid-genomics-inc.github.io/smn-repeat-structure/media/strata_session.mp4"><img src="docs/media/strata_session.png" width="34%" alt="PANGEA Strata replaying this study's session"></a><br>
  <sub>Left: the SMN region in PANGEA Vista, a personal diploid genome against GRCh38 and the HPRC release-2
  assemblies (<a href="https://diploid-genomics-inc.github.io/smn-repeat-structure/media/vista_session.mp4">39-second recording</a>). Middle: one haplotype (HG01099,
  maternal) traced through a pangenome graph of the region
  (<a href="https://diploid-genomics-inc.github.io/smn-repeat-structure/media/graph_trace.mp4">24-second recording</a>). Right: PANGEA Strata replaying this study's
  session (<a href="https://diploid-genomics-inc.github.io/smn-repeat-structure/media/strata_session.mp4">78-second recording</a>).</sub>
</p>

## About this release

I carried out this work as an employee of Diploid Genomics Inc. and checked with the company's officers before
releasing it. The company is not responsible for the scientific content; I take full responsibility for it.

**Why I post it here rather than on a preprint server.** I submitted the manuscript to bioRxiv, which declined to
post it. When I asked about the decision, bioRxiv replied:

> This is an evolving policy landscape. We now require researchers to be affiliated with an organization that can
> provide ethical oversight of research activities and ensure accountability in the event that ethical issues around
> the research or author behavior emerge. In the absence of a verifiable affiliation we cannot consider your
> submission.

After I explained my current affiliation, bioRxiv wrote:

> We would first like to emphasize that this decision was not in any way a reflection of the quality of your
> submission or the degree of its usefulness to the community; rather, it was simply because as a non-profit
> preprint server, we do not have the resources to perform extensive content verification beyond our standard
> screening procedures.

It is not clear to me which of the two is the reason. My further queries received no reply, possibly because bioRxiv
is short of staff, as its second reply suggests. So I share the results here, with the code that produces them, for
anyone interested in the science. The manuscript has not been peer reviewed, and the results are for research use,
not for clinical decisions.

**Why share it.** The results are scientifically interesting. They describe, haplotype by haplotype, how a medically
important region is built, tie that structure to the sequence of the SMN copies, and make the region a case for
studying how complex repeats evolve. I share them so that others can read, test and build on them.

The repository holds what is needed to check them: the code, the source of every input, and, for each number in the
manuscript, the code and files it came from. bioRxiv's second reply mentions content verification. By releasing the
work this way, I open that verification to anyone, citizen scientists included: a reader does not have to take the
results on trust, and can rerun them, check them, and see how each one was reached.

**More than a PDF.** Releasing on GitHub also lets me include more than a preprint server can hold:

- **One package.** The manuscript, the code that computes every number in it, and the result tables and figures stay
  together, versioned and checksummed, so the text and the code behind it stay in step.
- **Material a PDF cannot hold.** An interactive page,
  [diploid-genomics-inc.github.io/smn-repeat-structure](https://diploid-genomics-inc.github.io/smn-repeat-structure/),
  lets readers explore the main results for themselves, which makes the technical detail of the manuscript easier to
  follow; the screen recordings above show the region as it is explored.
- **Collaboration.** Anyone can point out an error, ask a question or propose a change through the repository's
  [issues](https://github.com/Diploid-Genomics-Inc/smn-repeat-structure/issues), or build on the code and the data;
  every change stays on record. For example, a reader asked how the study's bundle settings were chosen
  ([issue #1](https://github.com/Diploid-Genomics-Inc/smn-repeat-structure/issues/1)); the answer is a methods note
  with figures to explore,
  [Choosing the scale of a principal bundle decomposition](https://diploid-genomics-inc.github.io/smn-repeat-structure/bundle_scale.html).
  I welcome corrections and collaborations.

**Limitations and work in progress.** Like any study, this one has limitations, and I set them out in the
manuscript's Limitations section. I am also continuing the work: a more rigorous manuscript and further analysis are
under way, for example cross-checking the lineages and their history against other evolutionary models.

Some limits come from resources and from the data the study builds on. For example:

- I do not have the people to check that every assembly is correct, and I rely on the HPRC assemblies as released;
- the study reads assembled bases only, so no read confirms a copy, its order or its orientation.

An error in sources like these would carry into the results. But I have described and documented every step from the
data to the results, so such an error can be traced to where it entered and checked.

Within those limits, I believe the results are not trivial and are of interest to the wider scientific community, so
I release them here, in the open, for that community to read and test.

— Chen-Shan Chin / Jason Chin, December 2, 2026

## License and citation

- Repository: https://github.com/Diploid-Genomics-Inc/smn-repeat-structure
- License: the code is under the MIT License; the manuscript, figures, result tables and data are under CC BY-NC 4.0.
  See [LICENSE](LICENSE) for what each covers.
- Citation: Chin C-S (2026). *SMN1 lineages on a mirrored repeat: the large-scale structure of the SMN region against
  the SMN gene sequence in 438 assembled human haplotypes.* Manuscript, not peer reviewed.
  https://github.com/Diploid-Genomics-Inc/smn-repeat-structure. There is no preprint DOI (see
  [About this release](#about-this-release)).
- Citation file: [CITATION.cff](https://github.com/Diploid-Genomics-Inc/smn-repeat-structure/blob/main/CITATION.cff)
  gives the citation in a standard, machine-readable form; on the repository page, GitHub offers it in APA and BibTeX
  under "Cite this repository".

## Layout

| Path | What it holds |
|---|---|
| `scripts/` | the pipeline, steps `00`-`43` in order, plus `smnlib.py` (shared code), `chainrule.py`, `trace_io.py` (records the files each step opens) and `run_all.sh` |
| `results/copies/`, `results/bundles/`, `tables/` | the inputs carried over from the source study (SMN copy calls, the finer bundle decomposition, per-haplotype tables); checksums in `CLINICAL_INPUTS.sha256` |
| `results/decomp/` | the bundle decomposition this study uses (`smn.bed`) |
| `results/sv/` | every result table and summary the manuscript reads |
| `results/ledger.tsv` | one row per result file: what it is, what it supports, where it is used |
| `figures/` | the manuscript's figures, PNG and PDF, each drawn by a numbered step |
| `note/` | the manuscript's sources, the generated numbers and tables, and the PDF |
| `data/refs/`, `data/refs_seq/`, `data/outgroup/` | reference records and great-ape sequences fetched from NCBI |
| `data/hprc_r2_contigs_used.tsv` | every contig the study read, with its GenBank accession and the window taken from it |
| `data/SOURCES.md` | where each input came from, and the tool versions used |
| `docs/` | the interactive companion page (`index.html`, served by GitHub Pages), the methods note on choosing the bundle scale (`bundle_scale.html`) and, in `docs/media/`, the screen recordings and their poster images |
| `explore/bundle_scale/out/sweep.tsv` | the five decomposition runs compared in `docs/bundle_scale.html`: their counts, run times and commands |
| `LICENSE` | the two licenses: MIT for the code; CC BY-NC 4.0 for the manuscript, figures, result tables and data |
| `THIRD_PARTY_NOTICES.md` | the third-party material in the package (NCBI records and sequence, values transcribed from published articles) and its terms |
| `CITATION.cff` | how to cite the work; GitHub shows it as "Cite this repository" |
| `requirements.lock` | the Python packages, pinned |
| `VERSION`, `SHA256SUMS` | the commit this package was built from, and the sha256 of every file in it |

## Reproducing

Run every command from the repository root. What you can rerun depends on what you have.

**1. The manuscript's numbers and tables, from the result tables.**

```
python3 scripts/40_numbers.py     # rewrites note/numbers.tex, note/numbers.json and the note/tab_*.tex tables
python3 scripts/41_provenance.py  # rewrites the provenance table and figure
```

`40_numbers.py` recomputes every number the manuscript states and asserts the claims it makes in words; it stops at
the first disagreement. Three of its inputs are not in this package, being large and derived: the copy alignment and
the alignment with the ape outgroups (`results/sv/copies.aln.fa`, `copies_with_outgroups.aln.fa`, steps `02` and
`03`) and the GRCh38 window (step `00`). Make those three first, or ask me for them.

Of the 68 steps, 33 have every input they read in this package and rerun from it as it stands; the other 35 read data
that is regenerated (the windows and their decomposition, the copy sequences, the alignments, the structural
distances) or re-fetched (the ape region sequences, Chen et al.'s supplementary table). The PDF is built from
`note/note.tex` with any LaTeX that has the packages it loads, and does not depend on any of that.

**2. From the assemblies (needs the HPRC release-2 archive and the PANGEA binary).**

Set `STRATA_DATA_HPRC` to the directory holding `hprc_r2_full.agcrs` (and its `.mdbi`/`.mdbv`/`.midx`), then

```
sh scripts/run_all.sh
```

Step `00` cuts each haplotype's window out of the archive and decomposes it into bundles, writing about 790 MB into
`data/derived/windows/`; the later steps read it. The contigs and the window taken from each are listed in
`data/hprc_r2_contigs_used.tsv`, so the windows can be checked against the public assemblies. Steps `01` and `01b`
need PANGEA, steps `02` and `03` MAFFT, step `04a` IQ-TREE 2.

**The copy sequences the alignment reads.** Step `02` aligns one FASTA per haplotype of its SMN copies
(`data/derived/copy_seqs/`). Step `00b` states the rule that defines them - each copy is its window from
`win_start - 2000` to `win_end + 2000` (`results/copies/copy_calls.tsv`), reverse-complemented on the minus strand -
and rebuilds them from the windows (`--write`), or checks them against files already there (the default). Two kinds
of copy it cannot rebuild: 51 of the 872 aligned copies lie on 24 haplotypes that have no window of their own, and
HG00597 mat's SMN2 copy is joined from two pieces (step `02` leaves joined copies out). Rebuilding the alignment
exactly therefore needs the copy FASTAs of the source study; everything downstream of the alignment is in
`results/sv/`.

## What is not in this package

| Left out | Size | Why, and how to get it |
|---|---|---|
| `data/derived/windows/` | ~790 MB | written by step `00` from the HPRC archive |
| `data/derived/decomp/` | > 0.36 GB | step `00`'s working files from `pangea cohort bundle decomp`, including the MAP-graph index; read by step `34c` (the bundle decomposition itself is `results/decomp/smn.bed`) |
| `data/derived/copy_seqs/` | ~27 MB | rebuilt by step `00b` from the windows, apart from the copies named above |
| `results/sv/copies.fa`, `copies.aln.fa`, `copies_with_outgroups.aln.fa`, `copies_body_og.fa` | ~106 MB | written by steps `02`-`04a` |
| `results/sv/smn_struct.dist`, `results/sv/fine/smn_struct.dist` | ~36 MB | written by steps `01` and `01b` (`pangea cohort bundle dist`) |
| `data/outgroup/regions/`, `data/outgroup/regions_hap2/` | ~61 MB | the 5-18 Mb NCBI stretches around each ape's SMN gene, read by steps `14`, `15` and `35`; re-fetch from NCBI with the accession and coordinates in each file name |
| `papers/supp/chen2023/mmc2.xlsx` | | Chen et al. 2023 supplementary Table S6, read by step `11`; download it from the article (PMC9943720) and put it at that path |
| publishers' PDFs of the cited papers | | subscription copies; obtain from the publisher |
| the project's working notes, slides, exploration folders (apart from the sweep table above) and the parked side note | | internal to the study, not part of the manuscript |

## Environment

- Python 3.13 with the packages pinned in `requirements.lock`.
- PANGEA 0.27.0 (`pangea cohort bundle dist`, `pangea cohort bundle decomp`, `agc-rs get`) for steps `00`, `01`,
  `01b` and `34`.
- MAFFT v7.526 and IQ-TREE 2.4.0 for steps `02`, `03` and `04a`.
- The exact versions used are recorded in `data/SOURCES.md`.
