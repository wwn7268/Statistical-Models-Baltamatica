# S2: 2025 CUMCM Problem C, Question 1

This directory reproduces the manuscript case without redistributing the official raw XLSX. Start from the National Organizing Committee release page:

https://www.mcm.edu.cn/html_cn/node/03c91a444e62eee81a3740fa97a461a6.html

1. Obtain the official problem files from the release page above (see `official_source/redistribution_note.md`).
2. Run the Baltamatica preprocessing scripts under `scripts/baltamatica/preprocessing`.
3. Run the Stage A and A.1 model scripts; the frozen, deidentified analysis tables and key results are supplied for audit.
4. R and Python scripts are independent checks of the same formulas and estimation settings, not the primary implementation.

The manuscript uses 1,082 records, 267 women, and 1,020 draw-level observations after aggregation. Patient codes are removed from the distributed intermediate table; `patient_id` is an analysis-only sequential identifier. Results describe statistical associations in the competition data and are not clinical recommendations.
