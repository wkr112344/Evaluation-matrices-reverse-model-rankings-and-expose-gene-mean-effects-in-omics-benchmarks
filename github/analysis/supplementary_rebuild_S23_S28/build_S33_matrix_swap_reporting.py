"""Build Supplementary Table S33.

Focused view of the LINCS model-comparison survey (S30) on the single question
the manuscript cites it for: did a study test whether changing the public
evaluation matrix altered model ordering while predictions and evaluation
records were fixed?

Input : zenodo/supplementary/analysis_artifacts/S30_lincs_model_comparison_practices.csv
Output: zenodo/supplementary/S27_matrix_swap_reporting_survey.csv
"""
import csv
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
SRC = os.path.join(ROOT, 'zenodo', 'supplementary', 'analysis_artifacts', 'S30_lincs_model_comparison_practices.csv')
OUT = os.path.join(ROOT, 'zenodo', 'supplementary', 'S27_matrix_swap_reporting_survey.csv')

# Values and reason wording match the submitted S27 exactly. NR, NC and blank all mean
# 'not reported'; the reason differs for NR (generic) and NC (single reference only).
CODE = {
    'NR': 'No relevant test located in the examined materials',
    'NC': 'No relevant test located in the examined materials (single reference only)',
    '': 'No relevant test located in the examined materials',
}


def main():
    with open(SRC, newline='', encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))

    out = []
    for r in rows:
        raw = (r['reference_swap_model_reranking'] or '').strip()
        reported = 'Not reported' if raw in ('NR', 'NC', '') else 'Reported'
        out.append({
            'no': r['no'],
            'study': r['study_year'],
            'prediction_endpoint': r['prediction_endpoint'],
            'lincs_evaluation_reference': r['lincs_evaluation_reference'],
            'reported_model_comparisons': r['reported_model_comparisons'],
            'reference_swap_reported_in_examined_materials': reported,
            'reason_if_not': CODE.get(raw, ''),
            'source_url': r['source_url'],
        })

    with open(OUT, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    yes = sum(1 for r in out if r['reference_swap_reported_in_examined_materials'] == 'Reported')
    print('studies:', len(out), ' reported matrix swap in the examined materials:', yes)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
