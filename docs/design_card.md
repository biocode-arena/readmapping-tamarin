# Design card: tamarin (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.370 | 0.350 |
| strobealign | 0.643 | 0.661 |
| minimap2 | 0.379 | 0.383 |
| snap-aligner | 0.532 | 0.456 |
| bwa-mem2 | 0.277 | 0.311 |
| lra | 0.323 | 0.239 |
| nextgenmap | 0.478 | 0.406 |
| dragmap | 0.405 | 0.394 |
| ngmlr | 0.469 | 0.406 |
| bowtie2 | 0.295 | 0.306 |

strobealign explains the largest share of this tool's components alone (0.661).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.224.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_selection | Short-read clusters are evaluated in mate-support then seed-support order under finite evaluation and refinement budgets, with clipping and potential-improvement checks controlling extra alignment work. | no family/method fits: prioritised_extension_order requires stopping when further candidates cannot improve the result, whereas the extraction describes budget exhaustion and heuristic gates without that guarantee; relative_score_cutoff requires a fraction of best seed or chain support, not these alignment-score differences and clipping tests. |
| base_level_alignment | The initial ungapped short-read scorer finds a local quality-weighted matching segment along a candidate diagonal and can bypass gapped refinement. | no family/method fits literally: ungapped_extension specifies Hamming distance, whereas this path optimizes a locally reset score with quality-dependent mismatch penalties; window_alignment's listed clipped variant would hide the distinct ungapped shortcut if used for every local scorer. Its substitution scoring is mapped separately. |
| base_level_alignment | Clipped-tail shift probes propose two nearby diagonals, and a prefix/suffix optimization chooses one charged insertion or deletion and its breakpoint before deciding whether general DP is needed. | no family/method fits this specialized alignment strategy: it is neither ungapped comparison, fixed-anchor gap filling, seed extension with score-drop termination, nor unrestricted local window DP; the only one-gap variant in the codebook describes a free long gap, not this charged small gap. Its affine objective is already mapped, and it is not structural read splitting. |
| alignment_selection | Short-read placements with nearby same-strand starts are collapsed to the better score and one highest-scoring placement is selected, with no explicit stable or read-seeded random tie rule. | no family/method fits: the ontology lacks a generic best-only selection and coordinate-deduplication method; nearby-start collapse is not read-overlap-based secondary marking, unspecified sort ties are not random_tie_break, and alternatives are not all reported. Pair-specific scoring is already mapped under paired_end_handling. |
| alignment_selection | Long-read chain backtracking discounts reused prefixes and selects the greatest residual chain score as the sole placement, allowing an equal-scoring retry chain to replace the first result. | no family/method fits: residual-score best-chain selection is absent from the multi-mapping methods; the query-overlap test identifies a competing chain for MAPQ rather than marking secondary alignments, and there is neither read-seeded random selection nor all-hit reporting. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 196 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
