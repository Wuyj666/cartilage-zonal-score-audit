# Packaging changes

Scientific scripts are copied byte-for-byte except oa01_revision_summarize.py. Its manuscript-copying and historical-directory snapshot sections were removed; all numerical calculations and assertions are retained. The original summary script is archived here for comparison.

The runner stages inputs under the historical relative directory names to preserve execution semantics. It regenerates pre-LHFP-correction arrays in a separate output directory using an empty alias-addition override, then runs the frozen corrected configuration. Frozen plan files are unchanged. The override is logged and never replaces the frozen file. Expected prestudy controls and matching values are used only in legacy assertions, never to calculate scores.

Expected results are comparison targets, not generated outputs. Raw matrices, platform annotation, and curated sample metadata are computation inputs. Verification uses numerical tolerance 1e-12 and exact nonnumerical values/missingness.

The summary script also exports three newly regenerated control tables and the frozen target-gene table, replacing their previous carry-forward copy from the old manuscript directory. The reference summaries are never used to generate these exports. This is an output-packaging change.
