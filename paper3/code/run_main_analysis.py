#!/usr/bin/env python3
"""From the junction counts to the primary result of the paper.

usage: python code/run_main_analysis.py [--out DIR] [--no-model]

Reads data/main/junction_counts.tsv.gz and data/main/classified_all_exons.csv.gz (only its description of each
exon; the classes are computed again), writes the class of every exon, classified.csv and the results per species
to DIR (default: output/), compares them with the tables in data/main/, and then runs plan/primary_model.R
(needs R with lme4; about one minute). Needs numpy and pandas.
"""
import argparse, pathlib, shutil, subprocess, sys
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
MIN_READS, HIGH, LOW = 10, .9, .1
KEY = ['species', 'id']


def classify(j, min_reads=MIN_READS, high=HIGH, low=LOW):
    """One row per exon and run (L, R, S) -> one row per exon with its class."""
    j = j.assign(m=j[['L', 'R']].min(axis=1), total=j.L + j.R + j.S)
    j['n'] = 2 * j.m + j.S
    j['psi'] = 2 * j.m / j.n.where(j.n > 0)
    informative = j[j.n >= min_reads].groupby(KEY).psi.agg(samples='size', min_psi='min', max_psi='max')
    e = j.groupby(KEY)[['m', 'S', 'total']].sum().join(informative)
    e['samples'] = e.samples.fillna(0).astype(int)
    e['class'] = np.select([(e.samples == 0) & (e.total == 0), e.samples == 0, e.min_psi >= high, e.max_psi <= low],
                           ['no_rna', 'undetermined', 'error', 'low'], 'alternative')
    return e.reset_index()


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--out', default=ROOT / 'output', type=pathlib.Path)
    a.add_argument('--no-model', action='store_true', help='stop before the model in R')
    a = a.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    data = ROOT / 'data' / 'main'

    counts = pd.read_csv(data / 'junction_counts.tsv.gz', sep='\t')
    published = pd.read_csv(data / 'classified_all_exons.csv.gz', low_memory=False)
    exons = published[['species', 'kingdom', 'id', 'kind', 'length_class', 'exon_nt', 'sampled']]
    all_exons = exons.merge(classify(counts), on=KEY, validate='1:1')
    all_exons.to_csv(a.out / 'classified_all_exons.csv', index=False)
    both = all_exons.merge(published[KEY + ['class']], on=KEY, suffixes=('', '_published'))
    different = int((both['class'] != both.class_published).sum())
    print(f'{len(both)} exons classified, {different} differ from data/main/classified_all_exons.csv.gz')

    primary = all_exons[(all_exons.kind == 'candidate') & (all_exons.length_class == '1-51') & all_exons.sampled.astype(bool)]
    used = primary[primary['class'].isin(['error', 'alternative', 'low'])]
    used[['species', 'exon_nt', 'class', 'id', 'samples']].to_csv(a.out / 'classified.csv', index=False)
    table = pd.crosstab([primary.kingdom, primary.species], primary['class'])
    table.to_csv(a.out / 'classes_by_species.csv')
    for kingdom, d in used.groupby('kingdom', sort=False):
        k = int((d['class'] == 'error').sum())
        print(f'{kingdom}: {k}/{len(d)} classified candidates are annotation errors ({100 * k / len(d):.1f}%)')

    if not a.no_model:
        if not shutil.which('Rscript'):
            sys.exit('Rscript was not found: install R and lme4, or use --no-model')
        r = subprocess.run(['Rscript', str(ROOT / 'plan' / 'primary_model.R'), str(a.out / 'classified.csv'), str(ROOT / 'plan' / 'lineages.csv')],
                           stdout=subprocess.PIPE, text=True)
        (a.out / 'primary_model_output.txt').write_text(r.stdout)
        print(r.stdout)
        if r.returncode:
            sys.exit(r.returncode)
    sys.exit(1 if different else 0)


if __name__ == '__main__':
    main()
