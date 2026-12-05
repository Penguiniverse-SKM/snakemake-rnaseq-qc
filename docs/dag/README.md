# Workflow graphs

Dependency graphs written by Snakemake 9.27.2. `--forceall` is given so that every step appears, whether or not its output already exists. The commands only print the graph and run nothing.

| File | Content | Command |
|---|---|---|
| `rulegraph.mmd` / `rulegraph.dot` | One node per rule (21 nodes, 45 edges) | `./smk --forceall --rulegraph mermaid-js` (or `dot`) |
| `dag_6samples.mmd` / `dag_6samples.dot` | One node per job, 6 samples (67 nodes, 197 edges) | `./smk --forceall --dag mermaid-js` (or `dot`) |

The node counts include `all`. The rule graph is shown below. GitHub renders it as a diagram.

```mermaid
---
title: DAG
---
flowchart TB
	id0[all]
	id1[fastqc]
	id2[samtools_index]
	id3[samtools_sort]
	id4[hisat2_align]
	id5[hisat2_build]
	id6[count_matrix]
	id7[featurecounts]
	id8[validate_gtf]
	id9[gtf_to_bed12]
	id10[rseqc_infer_experiment_summary]
	id11[rseqc_infer_experiment]
	id12[rseqc_genebody_coverage]
	id13[rnaseqc]
	id14[collapse_gtf]
	id15[prepare_collapse_gtf]
	id16[collapse_gtf_report]
	id17[rnaseqc_notes]
	id18[multiqc]
	id19[multiqc_custom_content]
	id20[multiqc_check]
	style id0 fill:#D95757,stroke-width:2px,color:#333333
	style id1 fill:#D9BA57,stroke-width:2px,color:#333333
	style id2 fill:#57A1D9,stroke-width:2px,color:#333333
	style id3 fill:#5788D9,stroke-width:2px,color:#333333
	style id4 fill:#ADD957,stroke-width:2px,color:#333333
	style id5 fill:#95D957,stroke-width:2px,color:#333333
	style id6 fill:#D9A157,stroke-width:2px,color:#333333
	style id7 fill:#D9D357,stroke-width:2px,color:#333333
	style id8 fill:#576FD9,stroke-width:2px,color:#333333
	style id9 fill:#C6D957,stroke-width:2px,color:#333333
	style id10 fill:#57BAD9,stroke-width:2px,color:#333333
	style id11 fill:#57D3D9,stroke-width:2px,color:#333333
	style id12 fill:#57D9C6,stroke-width:2px,color:#333333
	style id13 fill:#57D995,stroke-width:2px,color:#333333
	style id14 fill:#D96F57,stroke-width:2px,color:#333333
	style id15 fill:#57D97C,stroke-width:2px,color:#333333
	style id16 fill:#D98857,stroke-width:2px,color:#333333
	style id17 fill:#57D9AD,stroke-width:2px,color:#333333
	style id18 fill:#7CD957,stroke-width:2px,color:#333333
	style id19 fill:#57D963,stroke-width:2px,color:#333333
	style id20 fill:#63D957,stroke-width:2px,color:#333333
	id16 --> id0
	id18 --> id0
	id2 --> id0
	id1 --> id0
	id7 --> id0
	id4 --> id0
	id13 --> id0
	id6 --> id0
	id20 --> id0
	id17 --> id0
	id10 --> id0
	id9 --> id0
	id12 --> id0
	id3 --> id2
	id4 --> id3
	id5 --> id4
	id7 --> id6
	id8 --> id7
	id3 --> id7
	id8 --> id9
	id11 --> id10
	id3 --> id11
	id9 --> id11
	id2 --> id12
	id3 --> id12
	id9 --> id12
	id16 --> id13
	id14 --> id13
	id3 --> id13
	id15 --> id14
	id8 --> id15
	id14 --> id16
	id15 --> id16
	id14 --> id17
	id13 --> id17
	id7 --> id18
	id1 --> id18
	id4 --> id18
	id13 --> id18
	id19 --> id18
	id11 --> id18
	id12 --> id18
	id17 --> id19
	id10 --> id19
	id18 --> id20
```
