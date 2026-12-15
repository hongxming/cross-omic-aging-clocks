import fs from 'node:fs/promises';
import path from 'node:path';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';

const here = process.cwd();
const counts = JSON.parse(await fs.readFile(path.join(here, 'counts.json'), 'utf8'));
const traits = ['hannum', 'grimage', 'phenoage', 'proteome', 'digestive', 'endocrine', 'hepatic', 'immune', 'metabolic'];
const names = {
  hannum: 'Hannum', grimage: 'GrimAge', phenoage: 'PhenoAge', proteome: 'Proteomic clock',
  digestive: 'Digestive MetBAG', endocrine: 'Endocrine MetBAG', hepatic: 'Hepatic MetBAG',
  immune: 'Immune MetBAG', metabolic: 'Metabolic MetBAG',
};
const lds = new Map(counts.ldsc.map(x => [x.trait, x]));
const mr = new Map(counts.mr.map(x => [x.trait, x]));
const outDir = path.resolve(here, 'pre_table');
await fs.mkdir(outDir, { recursive: true });

const wb = Workbook.create();
const sh = wb.worksheets.add('Variant counts');
sh.showGridLines = false;
sh.getRange('A1:D55').format.font = { name: 'Arial', size: 10, color: '#111111' };
sh.getRange('A1:D55').format.verticalAlignment = 'center';
sh.getRange('A1:D55').format.rowHeight = 21;
sh.getRange('A1:A55').format.columnWidth = 26;
sh.getRange('B1:B55').format.columnWidth = 24;
sh.getRange('C1:C55').format.columnWidth = 29;
sh.getRange('D1:D55').format.columnWidth = 34;
sh.getRange('A2').values = [['Supplementary Table 17']];
sh.getRange('A2').format.font = { name: 'Arial', size: 14, bold: true, color: '#111111' };
sh.getRange('A3').values = [['Variant counts for LDSC, PLACO+, and MR']];
sh.getRange('A5').values = [['A. GWAS-level variant counts']];
sh.getRange('A5').format.font.bold = true;
sh.getRange('A7:D7').values = [['Aging clock', 'Omics layer', 'Variants in LDSC sumstats', 'GWAS variants after preliminary MR QC']];
sh.getRange('A7:D7').format.rowHeight = 40;
const dataA = traits.map(t => [
  names[t], traits.indexOf(t) < 3 ? 'DNA methylation' : t === 'proteome' ? 'Proteomic' : 'Metabolomic',
  lds.get(t).unique_variants_in_sumstats, mr.get(t).variants_after_preliminary_MR_GWAS_QC,
]);
sh.getRange('A8:D16').values = dataA;
sh.getRange('C8:D16').setNumberFormat('#,##0');
sh.getRange('C8:D16').format.horizontalAlignment = 'right';

sh.getRange('A19').values = [['B. PLACO+ pairwise variant counts']];
sh.getRange('A19').format.font.bold = true;
sh.getRange('A21:C21').values = [['Clock 1', 'Clock 2', 'Variants tested']];
sh.getRange('A22:C44').values = counts.placo.map(x => [names[x.clock1], names[x.clock2], x.tested_variant_records]);
sh.getRange('C22:C44').setNumberFormat('#,##0');
sh.getRange('C22:C44').format.horizontalAlignment = 'right';

for (const address of ['A7:D7', 'A21:C21']) {
  const r = sh.getRange(address);
  r.format.fill = '#33465B';
  r.format.font = { name: 'Arial', size: 10, bold: true, color: '#FFFFFF' };
  r.format.wrapText = true;
  r.format.horizontalAlignment = 'center';
  r.format.borders = { preset: 'inside', style: 'thin', color: '#FFFFFF' };
}
for (const [first, last, right] of [[8, 16, 'D'], [22, 44, 'C']]) {
  for (let row = first; row <= last; row++) {
    if ((row - first) % 2 === 1) sh.getRange(`A${row}:${right}${row}`).format.fill = '#F3F5F7';
  }
  sh.getRange(`A${last}:${right}${last}`).format.borders = { bottom: { style: 'thin', color: '#929BA5' } };
}

sh.getRange('A46').values = [['Notes']];
sh.getRange('A46').format.font.bold = true;
const notes = [
  'LDSC: Unique variants in formatted sumstats, before LD-score matching and extreme-χ² filtering.',
  'MR: Whole outcome GWAS after preliminary QC, before matching to eQTL instruments.',
  'Preliminary MR QC excludes missing IDs, invalid effect estimates, SE ≤0, and invalid P values.',
  'Exact duplicate records are counted once; conflicting records sharing a variant ID are excluded.',
  'No outcome association significance threshold is applied to the preliminary MR GWAS count.',
  'PLACO+: Harmonized variant records tested for each cross-omic clock pair.',
  'Variant counts may include indels in the preliminary MR GWAS datasets.',
];
for (let i = 0; i < notes.length; i++) {
  sh.getRange(`A${47+i}`).values = [[notes[i]]];
  sh.getRange(`A${47+i}`).format.font = { name: 'Arial', size: 10, color: '#444444' };
}

function sourceNote(cell, text) {
  wb.notes.add({ id: `Variant counts:${cell}`, target: { cell: { sheetName: sh.name, sheetId: sh.sheetId, address: cell } }, authorId: '', createdAt: '', body: { plainText: text } });
}
for (let i = 0; i < traits.length; i++) {
  const t = traits[i], row = 8+i;
  sourceNote(`C${row}`, `Source: ${path.basename(lds.get(t).source)}. Unique nonmissing variant identifiers counted directly in the existing LDSC-formatted input file.`);
  sourceNote(`D${row}`, `Source: ${path.basename(mr.get(t).source)}. Whole-GWAS preliminary QC consistent with revised MR input handling, before eQTL matching. Raw records: ${mr.get(t).raw_rows}; missing identifiers: ${mr.get(t).missing_identifier_rows}; invalid association-statistic records: ${mr.get(t).invalid_statistic_rows}; conflicting duplicate identifiers: ${mr.get(t).conflicting_identifier_groups}.`);
}
for (let i = 0; i < counts.placo.length; i++) {
  sourceNote(`C${22+i}`, `Source: ${path.basename(counts.placo[i].source)}. Final rows reported by the original completed PLACO+ run after harmonization.`);
}

wb.recalculate();
const output = await SpreadsheetFile.exportXlsx(wb);
await output.save(path.join(outDir, 'Supplementary_Table_17_Variant_Counts.xlsx'));
