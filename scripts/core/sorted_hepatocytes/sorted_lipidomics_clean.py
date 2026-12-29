#!/usr/bin/env python3
"""
Merge and clean the sorted-hepatocyte lipidomics exactly as the FCG and GDX
lipid inputs were cleaned, so that the sorted data enter the analysis on the
same footing.

Recipe (derived 2026-12-05 by diffing the repo's raw FCG export
../misc/data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv, 1,386 rows, against the matrix the
analysis reads, ../misc/data/metabolomics/Lipid_data_file_JPC_cleaned.csv, 1,254
lipids; and from the repo's own intake code, scripts/core/wdsd_intake.R):

  1. Normalized_TIC curated MS-DIAL tables only (RawData and Normalized_BMIS
     are not read), negative and positive mode stacked.
  2. Avg QC = mean intensity over the pooled-QC injections (in the FCG export
     the "Avg QC" column equals this mean to within 0.2%).
  3. Drop internal standards ("IS:" prefix or Ontology "IS") and
     isotope-labelled features (wdsd_intake.R rule).
  4. Replicate ions: where one Metabolite name is measured more than once
     (other ion mode or other adduct), keep the row with the HIGHER Avg QC
     and drop the rest. In FCG this left every name "Unique".
  5. Canonical names with the repo's wp1_canonical_lipid() rule
     (scripts/core/cyp2c38_reference.R): final pipe-delimited annotation,
     "CLASS structure" -> "CLASS(structure)".
  6. Drop the repository-excluded classes (wdsd_intake.R):
     BA, DGGA, HBMP, LPE-N, NATau, PEtOH, PMeOH, SL, CAR, SPB, VAE;
     and the acyl-sphingolipids FCG also dropped (Ontology ASM, Cer_EOS,
     Cer_EODS; their names carry "(FA ..)"). Together steps 3-6 reproduce
     the FCG 1,386 -> 1,254 reduction exactly (CAR 49, SL 24, ASM 18,
     DGGA 10, PMeOH 8, LPE-N 7, PEtOH 5, Cer_EOS/EODS 3, SPB 3, BA 2, HBMP 1,
     NATau 1, VAE 1).
  7. Canonical names must be unique; a collision keeps the higher Avg QC
     (logged; none expected).
Since 22 December 2026 steps 3, 4 and 7 are replaced by the Workflow 49 ledger and
the Workflow 50 crosswalk (see clean()); the rest of the recipe is unchanged.

A QC CV <= 30% flag is added (wdsd_intake.R keep_qc30) but NOT applied, as in
the primary FCG and WDSD analyses.

Usage as a module:  from sorted_lipidomics_clean import clean
Usage as a script:  python3 -I sorted_lipidomics_clean.py TAR OUT
    writes OUT/sorted_lipidomics_clean_TIC.csv  (canonical name x 20 samples)
           OUT/sorted_lipidomics_clean_ledger.csv (every row and its fate)
"""
import sys, os, io, re, tarfile, zipfile
import numpy as np
import pandas as pd

TIC = 'Normalized_TIC/Normalized-TIC_curated_TIC.txt'
EXCLUDED_CLASSES = {'BA', 'DGGA', 'HBMP', 'LPE-N', 'NATau', 'PEtOH', 'PMeOH', 'SL', 'CAR', 'SPB', 'VAE'}
EXCLUDED_ONTOLOGY = {'ASM', 'Cer_EOS', 'Cer_EODS'}
FEMALE, MALE = list(range(6, 11)), list(range(1, 6))
LIPIDOMICS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'misc', 'data', 'metabolomics')
EXPERIMENT = 'sorted_hepatocytes_exp1_20261106'


def canonical(x):  # wp1_canonical_lipid()
    lab = re.sub(r'^.*\|', '', str(x).strip()).strip()
    return re.sub(r'^([^\s()]+)\s+(.+)$', r'\1(\2)', lab)


def _read_mode(zf):
    lines = zf.read(TIC).decode('utf-8', errors='replace').splitlines()
    assert re.match(r'^\t*Class\t', lines[0]) and lines[4].startswith('Alignment ID')
    cls = lines[0].split('\t')
    df = pd.read_csv(io.StringIO('\n'.join(lines[4:])), sep='\t', dtype=str,
                     keep_default_na=False, quoting=3)
    return df, cls


class _DirMember:
    """Minimal stand-in for zipfile.ZipFile.read() over an unpacked mode folder."""
    def __init__(self, root):
        self.root = root

    def read(self, member):
        with open(os.path.join(self.root, member), 'rb') as fh:
            return fh.read()


def clean(tar_path):
    """Return (matrix, ledger, samples). matrix: index = canonical lipid,
    columns = the 20 sample names, TIC intensities (not logged)."""
    tabs = {}
    if os.path.isdir(tar_path):
        # Repository copy (12 December 2026): the curated tables tracked under
        # ../misc/data/metabolomics/sorted_hepatocytes_exp1_20261106/raw/<mode>/
        # are the same members as in the facility tar, with LF line endings.
        for mode in ('neg', 'pos'):
            tabs[mode] = _read_mode(_DirMember(os.path.join(tar_path, mode)))
    else:
        with tarfile.open(tar_path) as tf:
            for m in tf.getmembers():
                mo = re.search(r'_(neg|pos)\.zip$', m.name)
                if mo:
                    tabs[mo.group(1)] = _read_mode(zipfile.ZipFile(io.BytesIO(tf.extractfile(m).read())))
    assert set(tabs) == {'neg', 'pos'}, tabs.keys()
    samples = [c for c in tabs['neg'][0].columns if re.fullmatch(r'\d+_M\d+_(PC|PP)', c)]
    assert len(samples) == 20
    parts = []
    for mode, (df, cls) in tabs.items():
        cols = list(df.columns)
        for c in samples:  # sex/zone labels in the header must match M1-5 male, M6-10 female
            mouse, zone = re.fullmatch(r'\d+_M(\d+)_(PC|PP)', c).groups()
            expect = ('female' if int(mouse) in FEMALE else 'male') + \
                     ('_pericentral' if zone == 'PC' else '_periportal')
            assert cls[cols.index(c)] == expect, (mode, c)
        qc = [c for c in cols if re.fullmatch(r'QC\d+', c)]
        d = df[['Alignment ID', 'Average Mz', 'Average Rt(min)', 'Metabolite name', 'Adduct type', 'Ontology']
               + samples + qc].copy()
        d[samples + qc] = d[samples + qc].astype(float)
        d['avg_qc'] = d[qc].mean(axis=1)
        d['qc_cv_percent'] = 100 * d[qc].std(axis=1, ddof=1) / d['avg_qc']
        d['ion_mode'] = mode
        d['n_qc'] = len(qc)
        parts.append(d.drop(columns=qc))
    L = pd.concat(parts, ignore_index=True)
    L['canonical'] = L['Metabolite name'].map(canonical)
    L['lipid_class'] = L['canonical'].str.replace(r'\(.*$', '', regex=True)
    L['fate'] = ''
    # 22 Dec 2026: duplicates and names come from Workflow 49 (one row per lipid: same name, or same
    # formula and retention time) and Workflow 50 (the FCG name when it is the same peak), as for
    # every other experiment. Steps 3, 4 and 7 of the 5 December recipe matched names only.
    led = pd.read_csv(os.path.join(LIPIDOMICS, EXPERIMENT, f'{EXPERIMENT}_feature_ledger.csv'), dtype=str)
    led = led.set_index(['ion_mode', 'alignment_id'])
    key = pd.MultiIndex.from_arrays([L.ion_mode, L['Alignment ID']])
    assert led.index.is_unique and set(led.index) == set(key), 'Workflow 49 ledger and export differ'
    led = led.loc[key]
    assert (led.metabolite_name.values == L['Metabolite name'].values).all()
    L['fate'] = led.fate.values
    kept_row = L.fate == 'kept'
    cw = pd.read_csv(os.path.join(LIPIDOMICS, 'lipid_crosswalk.csv'), dtype=str)
    cw = cw[cw.experiment == EXPERIMENT].set_index('lipid').canonical_matrix_name
    L.loc[kept_row, 'canonical'] = cw.loc[led.reported_as.values[kept_row]].values
    L['lipid_class'] = L['canonical'].str.replace(r'\(.*$', '', regex=True)
    L.loc[kept_row & L.lipid_class.isin(EXCLUDED_CLASSES), 'fate'] = 'excluded_class'
    L.loc[(L.fate == 'kept') & L.Ontology.isin(EXCLUDED_ONTOLOGY), 'fate'] = 'excluded_acyl_sphingolipid'
    L['qc_cv_le_30'] = L.qc_cv_percent <= 30
    kept = L[L.fate == 'kept'].set_index('canonical')
    assert kept.index.is_unique
    return kept[samples].copy(), L.drop(columns=samples), samples, kept


if __name__ == '__main__':
    TAR, OUT = sys.argv[1:3]
    os.makedirs(OUT, exist_ok=True)
    M, ledger, samples, kept = clean(TAR)
    M.to_csv(os.path.join(OUT, 'sorted_lipidomics_clean_TIC.csv'))
    ledger.to_csv(os.path.join(OUT, 'sorted_lipidomics_clean_ledger.csv'), index=False)
    print('rows per mode:', ledger.ion_mode.value_counts().to_dict())
    print('fates:', ledger.fate.value_counts().to_dict())
    print('kept lipids:', len(M), ' by mode:', kept.ion_mode.value_counts().to_dict())
