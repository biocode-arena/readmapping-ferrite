# Design card: ferrite (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.565 | 0.558 |
| strobealign | 0.751 | 0.800 |
| minimap2 | 0.589 | 0.633 |
| snap-aligner | 0.455 | 0.400 |
| bwa-mem2 | 0.445 | 0.492 |
| lra | 0.565 | 0.433 |
| nextgenmap | 0.698 | 0.600 |
| dragmap | 0.591 | 0.575 |
| ngmlr | 0.677 | 0.600 |
| bowtie2 | 0.385 | 0.389 |

strobealign explains the largest share of this tool's components alone (0.800).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.255.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_selection | Seed hits are collected in increasing occurrence order under a cumulative hit budget, so rarity affects which otherwise admissible hits are examined. | No family/method fits this rarity-ordered budget mechanism: high_occurrence_seed_filter covers per-key occurrence rejection, while prioritised_extension_order concerns candidate extension with improvement-based stopping rather than seed-hit collection. The budget value itself is not mapped. |
| candidate_selection | Only a prefix of vote-ranked paired-read clusters is eligible for gapped DP; later clusters can still survive ungapped evaluation. | No method fits literally: prioritised_extension_order/support_ranked is the nearest node, but its parent method requires stopping when further candidates cannot improve the result. This fixed per-pass eligibility budget makes no such improvement test and includes candidates that return ungapped. Ranking by votes itself is already included in diagonal_clustering. |
| alignment_selection | One winner is retained per read or mate from the pair objective, independent alignment scores or long-read group-chain scores, without explicit random tie breaking or secondary alternatives. | The multi_mapping_policy family is relevant but no method fits single-winner score selection with incumbent retention on ties: there is no overlap-based secondary marking, read-seeded random tie break or all-hits enumeration. The pair objective is already mapped in paired_end_handling; this entry concerns only the reporting choice. |
| mapping_quality | Long-read MAPQ uses the relative margin between the best and second-best diagonal-group chain scores and reduces confidence when best chain score per read length is low, without an anchor-count term. | The chain_margin family fits, but its only method, chain_score_ratio_with_anchor_count, explicitly requires anchor count, which this formula lacks. Score-margin methods require alignment scores, which the long-read path does not compute. A method-level mismatch cannot be repaired by using an unlisted variant. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 199 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
