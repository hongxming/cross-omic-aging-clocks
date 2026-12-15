import gc
import json
import math
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('data')
OUT = Path('.')
TRAITS = ['hannum', 'grimage', 'phenoage', 'proteome', 'digestive', 'endocrine', 'hepatic', 'immune', 'metabolic']
CHUNK = 500_000
NA = ['', ' ', '.', 'NA', 'N/A', 'n/a', 'na', 'NaN', 'nan', 'NULL', 'null', '#NA', '#N/A', '-']

def raw_source(trait):
    epi = {'hannum': 'GCST90014289', 'grimage': 'GCST90014288', 'phenoage': 'GCST90014292'}
    if trait in epi:
        return ROOT / (epi[trait] + '_buildGRCh37.tsv.gz'), dict(SNP='variant_id', CHR='chromosome', BP='base_pair_location', EA='A1', OA='A2', EAF='Freq1', BETA='Effect', SE='SE', P='p_value', N='N')
    if trait == 'proteome':
        return ROOT / 'Morseburg2025_Proteo_age_accel_summary_statistics.gz', dict(SNP='SNP', CHR='CHR', BP='BP', EA='ALLELE1', OA='ALLELE0', EAF='A1FREQ', BETA='BETA', SE='SE', P='P_BOLT_LMM', INFO='INFO')
    return ROOT / '5-MetBAG_EUR_NC' / (trait.capitalize() + '_fastGWA_EUR_noAF1.txt'), dict(SNP='SNP', CHR='CHR', BP='POS', EA='A1', OA='A2', BETA='BETA', SE='SE', P='P', N='N')

def normalize_ids(s):
    s = s.astype('string').str.strip()
    core = s.str.replace(r'^(?:rs)+', '', flags=re.I, regex=True)
    numeric = core.str.fullmatch(r'[0-9]+', na=False)
    s.loc[numeric] = 'rs' + core.loc[numeric]
    return s

def encode_ids(s, other):
    """Exact integer keys for rsIDs; disjoint keys for other identifiers."""
    s = normalize_ids(s)
    present = s.notna() & s.ne('') & ~s.isin(NA)
    ids = s.loc[present]
    rs = ids.str.fullmatch(r'rs[0-9]+', na=False).to_numpy()
    code = np.empty(len(ids), dtype=np.uint64)
    if rs.any():
        code[rs] = ids.iloc[np.flatnonzero(rs)].str.slice(2).astype('uint64').to_numpy()
    if (~rs).any():
        vals = ids.iloc[np.flatnonzero(~rs)]
        for idx, value in zip(np.flatnonzero(~rs), vals):
            if value not in other:
                other[value] = (1 << 63) + len(other)
            code[idx] = other[value]
    return code, present.to_numpy()

def chunks(path, mapping, all_fields=False):
    cols = list(mapping.values()) if all_fields else [mapping[k] for k in ['SNP', 'BETA', 'SE', 'P']]
    strcols = {mapping[k]: 'string' for k in ['SNP', 'CHR', 'EA', 'OA'] if k in mapping and mapping[k] in cols}
    return pd.read_csv(path, sep='\t', usecols=cols, dtype=strcols, na_values=NA,
                       keep_default_na=False, chunksize=CHUNK, low_memory=False)

def validity(d, mapping):
    b, se, p = [pd.to_numeric(d[mapping[k]], errors='coerce').to_numpy(dtype=float) for k in ['BETA', 'SE', 'P']]
    return np.isfinite(b) & np.isfinite(se) & (se > 0) & np.isfinite(p) & (p >= 0) & (p <= 1)

def mr_count(trait):
    path, mapping = raw_source(trait)
    start = time.time()
    key_chunks, valid_chunks, other = [], [], {}
    total = missing = invalid = 0
    for d in chunks(path, mapping):
        keys, present = encode_ids(d[mapping['SNP']], other)
        valid = validity(d, mapping)
        total += len(d)
        missing += int((~present).sum())
        invalid += int((~valid).sum())
        key_chunks.append(keys)
        valid_chunks.append(valid[present])
    ids = np.concatenate(key_chunks)
    valid = np.concatenate(valid_chunks)
    del key_chunks, valid_chunks, d
    gc.collect()
    order = np.argsort(ids)
    ids = ids[order]
    valid = valid[order]
    del order
    starts = np.r_[0, np.flatnonzero(ids[1:] != ids[:-1]) + 1]
    multiplicity = np.diff(np.r_[starts, len(ids)])
    one = multiplicity == 1
    n_final = int(valid[starts[one]].sum())
    duplicate_keys = ids[starts[~one]].copy()
    unique_nonmissing = len(starts)
    del ids, valid, starts, multiplicity, one
    gc.collect()

    conflict = exact_extra = 0
    # Count identical duplicates once and discard conflicting SNP records.
    if len(duplicate_keys):
        records = {}
        valid_dup = {}
        for d in chunks(path, mapping, all_fields=True):
            keys, present = encode_ids(d[mapping['SNP']], other)
            selected = np.isin(keys, duplicate_keys)
            if not selected.any():
                continue
            z = d.loc[present].iloc[np.flatnonzero(selected)].rename(columns={v: k for k, v in mapping.items()}).copy()
            z['SNP'] = keys[selected]
            for col in ['EA', 'OA']:
                z[col] = z[col].str.upper()
            for col in ['BP', 'EAF', 'BETA', 'SE', 'P', 'N', 'INFO']:
                if col not in z:
                    z[col] = np.nan
                z[col] = pd.to_numeric(z[col], errors='coerce')
            for row in z[['SNP', 'CHR', 'BP', 'EA', 'OA', 'EAF', 'BETA', 'SE', 'P', 'N', 'INFO']].itertuples(index=False, name=None):
                key = int(row[0])
                record = tuple(None if pd.isna(v) else v for v in row[1:])
                records.setdefault(key, set()).add(record)
                b, se, p = record[5:8]
                valid_dup[key] = b is not None and se is not None and p is not None and math.isfinite(b) and math.isfinite(se) and se > 0 and math.isfinite(p) and 0 <= p <= 1
        for key, unique_records in records.items():
            if len(unique_records) > 1:
                conflict += 1
            elif valid_dup[key]:
                n_final += 1
        del records, valid_dup
    result = dict(trait=trait, source=str(path), raw_rows=total, missing_identifier_rows=missing,
                  invalid_statistic_rows=invalid, unique_nonmissing_ids=unique_nonmissing,
                  duplicated_identifier_groups=len(duplicate_keys), conflicting_identifier_groups=conflict,
                  variants_after_preliminary_MR_GWAS_QC=n_final,
                  non_rs_identifiers=len(other), elapsed_seconds=round(time.time()-start, 1))
    return result

def ldsc_count(trait):
    path = ROOT / 'clocks_sumstats_eur' / (trait + '.sumstats.gz')
    keys, other = [], {}
    rows = missing = 0
    for d in pd.read_csv(path, sep='\t', usecols=['SNP'], dtype={'SNP': 'string'}, chunksize=CHUNK):
        k, present = encode_ids(d['SNP'], other)
        rows += len(d)
        missing += int((~present).sum())
        keys.append(k)
    count = len(np.unique(np.concatenate(keys)))
    return dict(trait=trait, source=str(path), rows=rows, missing_identifier_rows=missing,
                unique_variants_in_sumstats=count, duplicate_extra_rows=rows-missing-count)

def main():
    path = OUT / 'counts.json'
    results = json.loads(path.read_text()) if path.exists() else dict(ldsc=[], mr=[], placo=[])
    if not results['ldsc']:
        for t in TRAITS:
            r = ldsc_count(t)
            results['ldsc'].append(r)
        for t1 in TRAITS[:3] + ['proteome']:
            seconds = ['proteome'] + TRAITS[4:] if t1 != 'proteome' else TRAITS[4:]
            for t2 in seconds:
                p = ROOT / ('placo_' + t1 + '_' + t2 + '.log')
                m = re.search(r'rows\s*=\s*(\d+)\s*\|\s*sig\s*=\s*(\d+)', p.read_text())
                results['placo'].append(dict(clock1=t1, clock2=t2, tested_variant_records=int(m[1]), source=str(p)))
        path.write_text(json.dumps(results, indent=2))
    completed = {r['trait'] for r in results['mr']}
    for t in TRAITS:
        if t in completed:
            continue
        results['mr'].append(mr_count(t))
        path.write_text(json.dumps(results, indent=2))
        gc.collect()

if __name__ == '__main__':
    main()
