# python3 4_eQTL_MR_Colocalization/2_extract_gwas.py --source data --out eqtl_gwas_cache
import argparse
import concurrent.futures
import csv
import gzip
import json
import re
import time
from pathlib import Path

def normalize_snp(value):
    value = value.strip()
    core = re.sub(r'^(?:rs)+', '', value, flags=re.I)
    return 'rs' + core if core.isdigit() else value

def extract_one(trait, source, out, targets):
    epi = {'grimage':'GCST90014288', 'hannum':'GCST90014289', 'phenoage':'GCST90014292'}
    if trait in epi:
        path = source / (epi[trait] + '_buildGRCh37.tsv.gz')
        mapping = dict(SNP='variant_id',CHR='chromosome',BP='base_pair_location',EA='A1',OA='A2',EAF='Freq1',BETA='Effect',SE='SE',P='p_value',N='N')
    elif trait == 'proteome':
        path = source / 'Morseburg2025_Proteo_age_accel_summary_statistics.gz'
        mapping = dict(SNP='SNP',CHR='CHR',BP='BP',EA='ALLELE1',OA='ALLELE0',EAF='A1FREQ',BETA='BETA',SE='SE',P='P_BOLT_LMM',INFO='INFO')
    else:
        path = source / '5-MetBAG_EUR_NC' / (trait.capitalize() + '_fastGWA_EUR_noAF1.txt')
        mapping = dict(SNP='SNP',CHR='CHR',BP='POS',EA='A1',OA='A2',BETA='BETA',SE='SE',P='P',N='N')
    out.mkdir(parents=True, exist_ok=True)
    dest = out / (trait + '_instruments.tsv')
    meta_path = out / (trait + '_extraction.json')
    start = time.time()
    source_stat = path.stat()
    instrument_stat = (source/'eqtlgen_formr.csv').stat()
    signature = dict(source_path=str(path),source_size=source_stat.st_size,source_mtime_ns=source_stat.st_mtime_ns,
                     instrument_size=instrument_stat.st_size,instrument_mtime_ns=instrument_stat.st_mtime_ns)
    if dest.exists() and meta_path.exists():
        prior = json.loads(meta_path.read_text())
        if prior.get('signature') == signature:
            return prior
    reader = gzip.open if path.suffix == '.gz' else open
    columns = ['SNP','CHR','BP','EA','OA','EAF','BETA','SE','P','N','INFO']
    count = 0
    kept = 0
    temporary = dest.with_suffix('.partial')
    with reader(path, 'rt') as src, temporary.open('w') as dst:
        header = src.readline().rstrip('\r\n').split('\t')
        positions = {k:header.index(v) for k,v in mapping.items()}
        snp_index = positions['SNP']
        writer = csv.writer(dst, delimiter='\t', lineterminator='\n')
        writer.writerow(columns)
        for line in src:
            if not line.strip():
                continue
            count += 1
            prefix = line.split('\t', snp_index+1)
            snp = normalize_snp(prefix[snp_index])
            if snp not in targets:
                continue
            fields = line.rstrip('\r\n').split('\t')
            row = {k:fields[i] for k,i in positions.items()}
            row['SNP'] = snp
            row['EA'] = row['EA'].upper()
            row['OA'] = row['OA'].upper()
            writer.writerow([row.get(k,'NA') for k in columns])
            kept += 1
    temporary.replace(dest)
    meta = dict(trait=trait, signature=signature, raw_rows=count, selected_rows=kept,
                elapsed_seconds=round(time.time()-start,1), note='Extraction only; final harmonization and QC occur in R.')
    meta_path.write_text(json.dumps(meta, ensure_ascii=False, indent=2))
    return meta

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--traits', nargs='+', default=['hannum','grimage','phenoage','proteome','digestive','endocrine','hepatic','immune','metabolic'])
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    with (args.source/'eqtlgen_formr.csv').open() as f:
        targets = {normalize_snp(r['SNP']) for r in csv.DictReader(f)}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(extract_one,t,args.source,args.out,targets) for t in args.traits]
        for job in concurrent.futures.as_completed(jobs):
            job.result()

if __name__ == '__main__':
    main()
