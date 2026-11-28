# Frozen analysis records

These files preserve the original Chinese-language plans and JSON configurations without rewriting their dates or contents.

| Record | Role |
|---|---|
| 冻结方案_v1.md | Original anatomical tissue-block prestudy |
| 验证方案_v2.md / 验证参数_v2.json | Single-cell implementation, normal-layer control, input QC, background, and aggregation validation |
| 验证方案_v2.1_标识勘误.md / corresponding JSON | Source-supported LHFP to LHFPL6 identifier correction |
| 验证方案_v3_有限多种子.md / 验证参数_v3.json | Seven fixed seeds, paired condition differences versus within-condition variation, estimability, and three-module diagnostic |

The runner verifies the plan hashes embedded in the original v2 and v3 configurations. It preserves corrected and pre-correction outputs separately. Supplementary technical provenance remains accessible here while the English README describes how to execute the fixed analyses.
