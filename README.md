# The SMN region's large-scale repeat structure against the SMN gene sequence (HPRC release 2)

**[Interactive companion page](https://cschin.github.io/smn-repeat-structure/)** ·
**[Manuscript (PDF)](note/note.pdf)** · [What the study found](#what-the-study-found) ·
[How this work was done](#how-this-work-was-done) ·
[About this release](#about-this-release)

This repository holds the code, the result tables and the figures behind the manuscript
*SMN1 lineages on a mirrored repeat* (`note/note.pdf`, built from `note/note.tex` and `note/supplement.tex`).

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
[interactive page](https://cschin.github.io/smn-repeat-structure/) lets readers explore the structures directly.

## How this work was done

These results come from research and development on AI assistant tools for genomics and pangenomics. At the SMN
locus, that work turned up findings whose interest goes beyond commercial application: scientific results worth
sharing with the genomics and pangenome research community. The study also shows how one part of PANGEA can be used
to make such a discovery efficiently: the principal-bundle decomposition that PANGEA inherits from its predecessor,
the PanGenome Research Tool Kit (PGR-TK; Chin et al. 2023, *Nat Methods*,
[doi:10.1038/s41592-023-01914-y](https://doi.org/10.1038/s41592-023-01914-y)). The first pass took one day and the
refinement two weeks; the work continues (see "Limitations and work in progress" under
[About this release](#about-this-release)).

**From a viewer to an agent.** The first tool was PANGEA Vista, a desktop viewer for analyzing one person's diploid
genome alongside a pangenome. With the same principal-bundle decomposition, it lays the sample's two haplotypes
against GRCh38 and the HPRC assemblies and moves between bundle, distance, dotplot and graph views of a region in
seconds. That makes a locus like SMN quick to look at, but the looking is still done by hand, one region and one
question at a time, and an interesting pattern can be missed simply because no one thought to look for it.

A pangenome graph of the region shows the same problem more clearly. It is intriguing to look at, but it is hard to
summarize what it shows: to find the center of every palindrome, the axis about which the region mirrors itself, a
person has to trace each haplotype through the graph by eye, and that is not a trivial task.

<p align="center">
  <a href="https://cschin.github.io/smn-repeat-structure/media/vista_session.mp4"><img src="docs/media/vista_session.png" width="50%" alt="PANGEA Vista showing a diploid genome against the HPRC haplotypes at the SMN region"></a>
  <a href="https://cschin.github.io/smn-repeat-structure/media/graph_trace.mp4"><img src="docs/media/graph_trace.png" width="34%" alt="One haplotype traced through a pangenome graph of the SMN region"></a><br>
  <sub>Left: PANGEA Vista at the SMN region, with a personal diploid genome (sample hap1 and hap2) against GRCh38 and
  the HPRC release-2 assemblies, in the bundle, distance, dotplot and graph views
  (<a href="https://cschin.github.io/smn-repeat-structure/media/vista_session.mp4">39-second recording</a>).
  Right: one haplotype (HG01099, maternal) traced through a pangenome graph of the region; the slider moves along the
  haplotype, and the tracks below show where the walk is among the arm elements, the bundles, the repeat units and
  the SMN copies (<a href="https://cschin.github.io/smn-repeat-structure/media/graph_trace.mp4">24-second recording</a>).</sub>
</p>

PANGEA Strata (Research Intelligence Development Environment) is the next step: a research workbench the author is
developing, in which an AI agent carries more of the analysis while every step stays on record and open to checking.
This study was carried out with an AI agent (Claude, Anthropic) working in Strata. In the words of its design
documents, Strata rests on four ideas:

- **Traceable.** "Every step leaves a record the scientist can check: what was asked, what the model answered, which
  code ran where and on what, which files each command changed, and what a person still has to judge."
- **Reproducible.** "Confidence comes from checks and a record, not from the model: every number computed from the
  data by code, never typed in by the AI, and traceable back to the data; every citation checked; every analysis
  re-runnable; every claim open to a second look."
- **The human takes final responsibility.** "The researcher keeps the questions, the interpretation, and the
  decisions on what to believe and publish. The agent runs, checks, packages and drafts; by default it proposes and
  asks before acting."
- **Tools for checking and review, to catch the AI's mistakes.** For a researcher without long experience of software
  and of how AI agents behave, "the risk is not a tool that fails visibly; it is a plausible result with errors they
  cannot see." So the workbench checks the project's files after each step, has the work read by a reviewer that sees
  only the finished document, and keeps a list of what a person must judge, each item marked by whoever checked it.

This repository comes from an AI-assisted research session in Strata and was built by Strata's package and release
modules. It follows the same practice: every number the manuscript states is computed by `scripts/40_numbers.py` and
checked by an assertion, `note/numbers.json` records the code and the files behind each number, `results/ledger.tsv`
records what each result file supports, and `scripts/run_all.sh` reruns the whole analysis from the original data.

<p align="center">
  <a href="https://cschin.github.io/smn-repeat-structure/media/strata_session.mp4"><img src="docs/media/strata_session.png" width="50%" alt="PANGEA Strata replaying this study's session"></a><br>
  <sub>PANGEA Strata replaying this study's session: the conversation with the agent, the project's files,
  references and manuscript, and what a person still has to judge.
  <a href="https://cschin.github.io/smn-repeat-structure/media/strata_session.mp4">Watch the 78-second screen recording.</a></sub>
</p>

PANGEA Vista and PANGEA Strata are the property of Diploid Genomics Inc. and are not publicly released at present.
Limited access for reviewers or collaborators may be possible; ask through the repository's
[issues](https://github.com/cschin/smn-repeat-structure/issues).

## About this release

This work was carried out by Chen-Shan Chin as an employee of Diploid Genomics Inc. Chen-Shan Chin checked with the
company's officers before releasing it. The company is not responsible for the scientific content; Chen-Shan Chin
takes full responsibility for it.

**Why it is posted here rather than on a preprint server.** The manuscript was submitted to bioRxiv, which declined
to post it. Asked about the decision, bioRxiv replied:

> This is an evolving policy landscape. We now require researchers to be affiliated with an organization that can
> provide ethical oversight of research activities and ensure accountability in the event that ethical issues around
> the research or author behavior emerge. In the absence of a verifiable affiliation we cannot consider your
> submission.

After the author explained their current affiliation, bioRxiv wrote:

> We would first like to emphasize that this decision was not in any way a reflection of the quality of your
> submission or the degree of its usefulness to the community; rather, it was simply because as a non-profit
> preprint server, we do not have the resources to perform extensive content verification beyond our standard
> screening procedures.

It is not clear which of the two is the reason. Further queries received no reply, possibly because bioRxiv is short
of staff, as its second reply suggests. The results are therefore shared here, with the code that produces them, for
anyone interested in the science. The manuscript has not been peer reviewed, and the results are for research use,
not for clinical decisions.

**Why release it anyway.** Vista and Strata were built so that work like this can be done quickly and still be
checked. Vista makes a region quick to look at; Strata lets an agent take the analysis further while keeping a record
of every step.

This repository carries that record forward: the code, the source of every input, and, for each number in the
manuscript, the code and files it came from.

bioRxiv's second reply mentions content verification. With the work released this way, that verification is open to
anyone, citizen scientists included: a reader does not have to take the results on trust, and can rerun them, check
them, and see how each one was reached.

**More than a PDF.** Releasing on GitHub also lets the work carry more than a preprint server holds:

- **One package.** The manuscript, the code that computes every number in it, and the result tables and figures stay
  together, versioned and checksummed, so the text and the code behind it stay in step.
- **Material a PDF cannot hold.** An interactive page,
  [cschin.github.io/smn-repeat-structure](https://cschin.github.io/smn-repeat-structure/), lets readers explore the
  main results for themselves, which makes the technical detail of the manuscript easier to follow; the screen
  recordings above show the tools at work.
- **Collaboration.** Anyone can point out an error, ask a question or propose a change through the repository's
  [issues](https://github.com/cschin/smn-repeat-structure/issues), or build on the code and the data; every change
  stays on record. Corrections and collaborations are welcome.

**Limitations and work in progress.** Like any study, this one has limitations, and the manuscript sets them out in
its Limitations section. The work also continues: a more rigorous manuscript and further analysis are under way, for
example cross-checking the lineages and their history against other evolutionary models.

Some limits come from resources and from the data the study builds on. For example:

- the author does not have the people to check that every assembly is correct, and relies on the HPRC assemblies as
  released;
- the study reads assembled bases only, so no read confirms a copy, its order or its orientation.

An error in sources like these would carry into the results. But every step from the data to the results is described
and documented, so such an error can be traced to where it entered and checked.

Within those limits, the author believes the results are not trivial and are of interest to the wider scientific
community, so they are released here, in the open, for that community to read and test.

## License and citation

- Repository: https://github.com/cschin/smn-repeat-structure
- License: the code is under the MIT License; the manuscript, figures, result tables and data are under CC BY-NC 4.0.
  See [LICENSE](LICENSE) for what each covers.
- Citation: Chin C-S (2026). *SMN1 lineages on a mirrored repeat: the large-scale structure of the SMN region against
  the SMN gene sequence in 438 assembled human haplotypes.* Manuscript, not peer reviewed.
  https://github.com/cschin/smn-repeat-structure. There is no preprint DOI (see
  [About this release](#about-this-release)).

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
| `docs/` | the interactive companion page (`index.html`, served by GitHub Pages) and, in `docs/media/`, the screen recordings and their poster images |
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
`03`) and the GRCh38 window (step `00`). Make those three first, or ask the author for them.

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
| the project's working notes, slides, exploration folders and the parked side note | | internal to the study, not part of the manuscript |

## Environment

- Python 3.13 with the packages pinned in `requirements.lock`.
- PANGEA 0.27.0 (`pangea cohort bundle dist`, `pangea cohort bundle decomp`, `agc-rs get`) for steps `00`, `01`,
  `01b` and `34`.
- MAFFT v7.526 and IQ-TREE 2.4.0 for steps `02`, `03` and `04a`.
- The exact versions used are recorded in `data/SOURCES.md`.
