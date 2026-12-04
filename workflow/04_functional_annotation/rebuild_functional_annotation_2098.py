from pathlib import Path
import csv
import argparse
import filecmp
import re
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import groupby
workflow = Path(__file__).resolve().parent
repo = workflow.parent.parent
parser = argparse.ArgumentParser(description="Rebuild the GMGA protein, KO and heatmap tables.")
parser.add_argument("--annotations-dir", required=True, type=Path, help="Folder containing egg_result_1.emapper.annotations through egg_result_8.emapper.annotations")
parser.add_argument("--ko-map", required=True, type=Path, help="KEGG_ko mapping table used for this study")
parser.add_argument("--representatives", type=Path, default=repo / "figures/catalogue_quality/2098_Species Annotation.tsv")
parser.add_argument("--catalogue", type=Path, default=repo / "metadata/3788_MAGs.tsv")
parser.add_argument("--outdir", type=Path, default=workflow / "results")
args = parser.parse_args()
output = args.outdir
batches = [args.annotations_dir / f"egg_result_{i}.emapper.annotations" for i in range(1, 9)]
for source in [args.representatives, args.catalogue, args.ko_map, *batches]:
    if not source.is_file():
        parser.error(f"Input file missing: {source}")

def read_table(path):
    with path.open('rb') as f:
        bom = f.read(2)
    with path.open(encoding='utf-16' if bom in (b'\xff\xfe', b'\xfe\xff') else 'utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')
def writer(stack, path, header):
    stream = stack.enter_context(path.open('w', encoding='utf-8', newline=''))
    w = csv.writer(stream, delimiter='\t', lineterminator='\n')
    w.writerow(header)
    return w

rep = {r['user_genome']:r for r in read_table(args.representatives)}
all_mags = {r['user_genome'] for r in read_table(args.catalogue) if r['representative species'].lower()=='yes'}
assert len(rep)==2098 and set(rep)==all_mags
block = {m.encode():i%48 for i,m in enumerate(sorted(rep))}
maps = defaultdict(set)
fields = ['Category','Subcategory','Pathway_Name','Gene_Symbol','Enzyme_Name','EC_Number']
for r in read_table(args.ko_map):
    maps[r['KEGG_ko'].strip()].add(tuple(r[k].strip() for k in fields))
cats = {'Metabolism','Cellular Processes','Environmental Information Processing','Genetic Information Processing'}
def eligible(cat,sub):
    return cat in cats and bool(sub) and not ('cellular community' in sub.lower() and 'eukaryot' in sub.lower())
ko_to_heat = {k: sorted({(row[0],row[1]) for row in vals if eligible(*row[:2])}) for k,vals in maps.items()}
expected = dict(zip('K02588 K01601 K03518 K03520 K01113 K01077 K02036 K00368 K00376 K00390 K00392 K17224'.split(), [113,301,1051,828,759,716,1488,817,235,1083,680,247]))
names = dict(zip(expected, ('nifH','rbcL','coxS','coxL/cutL','phoD','alkaline phosphatase (phoA-associated)','pstB','nirK','nosZ','cysH','sir','soxB')))
pattern = re.compile(rb'^(.+?_bin\.\d+)(?:_|$)')
ko_pattern = re.compile(rb'(?:ko:)?(K\d{5})')
unused_ids=set()
observed_ko=set()
coverage=defaultdict(lambda: [0,0])
heat_members=set()
n_detail=0
n_count=0
output.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(prefix='ko_export_',dir=output) as tmpdir:
    stage=Path(tmpdir)
    bins=[stage/f'b{i}' for i in range(48)]
    with ExitStack() as stack:
        streams=[stack.enter_context(p.open('wb')) for p in bins]
        for i, fpath in enumerate(batches, start=1):
            qi=ki=None
            with fpath.open('rb') as file:
                for line in file:
                    if line.startswith(b'#query\t'):
                        cols=line.rstrip().split(b'\t')
                        qi,ki=cols.index(b'#query'),cols.index(b'KEGG_ko')
                    if line.startswith(b'#') or not line.strip(): continue
                    if ki is None:raise ValueError(f'Missing header: {fpath}')
                    parts=line.split(b'\t',max(qi,ki)+1)
                    gene=parts[qi]
                    mag=pattern.match(gene)
                    if not mag:raise ValueError(gene)
                    mag=mag.group(1)
                    if mag not in block:
                        unused_ids.add(mag);continue
                    field=parts[ki].strip()
                    if field in (b'',b'-'):continue
                    for token in set(field.split(b',')):
                        match=ko_pattern.fullmatch(token.strip())
                        if not match:raise ValueError(token)
                        streams[block[mag]].write(mag+b'\t'+match[1]+b'\t'+gene+b'\n')
            print('read batch',i,flush=True)
    detail='MAG_protein_KO_assignments_2098.tsv'
    counts='MAG_KO_counts_2098.tsv'
    heat='function_input_2098.tsv'
    annot='KO_pathway_mapping.tsv'
    cov='functional_annotation_coverage_2098.tsv'
    marker='marker_KO_reproducibility_2098.tsv'
    with ExitStack() as stack:
        wd=writer(stack,stage/detail,['user_genome','protein_id','KO'])
        wc=writer(stack,stage/counts,['user_genome','KO','distinct_protein_count'])
        wh=writer(stack,stage/heat,['user_genome','d','p','Completeness','Contamination','KEGG_ko','Category','Subcategory','count'])
        for bp in bins:
            with bp.open('rb') as f: lines=sorted(set(f))
            for key,group in groupby(lines,key=lambda line:line.split(b'\t',2)[:2]):
                m,k=(val.decode() for val in key)
                n=0
                for line in group:
                    protein=line.rstrip(b'\n').split(b'\t',2)[2].decode()
                    wd.writerow((m,protein,k))
                    n+=1
                wc.writerow((m,k,n)); n_detail+=n; n_count+=1
                observed_ko.add(k);coverage[m][0]+=1;coverage[m][1]+=n
                tax=rep[m]
                for category,sub in ko_to_heat.get(k,[]):
                    wh.writerow((m,tax['classification'],tax['Phylum'],tax['Completeness'],tax['Contamination'],k,category,sub,n))
                    heat_members.add(m)
            del lines
            bp.unlink()
    with ExitStack() as stack:
        wa=writer(stack,stage/annot,['KO',*fields,'reference_entry','in_heatmap'])
        for k in sorted(observed_ko):
            for row in sorted(maps.get(k) or {('','','','','','')}):
                wa.writerow([k,*row,'yes' if k in maps else 'no','yes' if eligible(*row[:2]) else 'no'])
        wv=writer(stack,stage/cov,['user_genome','distinct_KOs','protein_KO_assignments','in_heatmap'])
        for m in sorted(rep):
            wv.writerow((m,*coverage[m],'yes' if m in heat_members else 'no'))
    markers_check=Counter(); ids=set(); distinct=set(); count_check=0; pairs=0
    for row in read_table(stage/counts):
        m,k=row['user_genome'],row['KO']
        ids.add(m);distinct.add(k);pairs+=1;count_check+=int(row['distinct_protein_count'])
        if k in expected:markers_check[k]+=1
    assert ids==set(rep) and markers_check==expected and distinct==observed_ko and (pairs,count_check)==(n_count,n_detail)
    with ExitStack() as stack:
        wm=writer(stack,stage/marker,['marker','KO','representative_MAGs_with_KO','denominator'])
        for k in expected:wm.writerow((names[k],k,markers_check[k],len(rep)))
    print('verified:',len(ids), 'representatives;',len(unused_ids),'excluded identifiers;',len(distinct),'KOs;',pairs,'pairs;',count_check,'protein-KO records;',len(heat_members),'heatmap MAGs',flush=True)
    pending = []
    for name in (detail, counts, annot, heat, cov, marker):
        target = output / name
        if not target.exists() or (name == detail and target.stat().st_size == 0):
            pending.append(name)
        elif not filecmp.cmp(stage / name, target, shallow=False):
            raise FileExistsError(f"Different output already exists: {target}. Choose another --outdir.")
    for name in pending:
        (stage / name).replace(output / name)
