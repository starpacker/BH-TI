"""Fail-closed assembly of the preserved interrupted fine contour and resumes.

No values are interpolated, generated from PathB or replaced by analytic zeros.
Only completed disjoint actual node sets can form the frozen64-node dataset.
"""
import csv,json,hashlib,io
from pathlib import Path
import mpmath as mp
from p4_complex_absorption import validate_raw_geometry,validate_metadata,ROOT


def merge_records(label,channel_parts,tail_parts):
    rows=sorted((r for part in channel_parts for r in part),key=lambda r:(int(r['node']),int(r['cyclic'])))
    tails=sorted((r for part in tail_parts for r in part),key=lambda r:tuple(int(r[s]) for s in ('node','cyclic','signout','sign1','sign2','n')))
    with mp.workdps(150):validate_raw_geometry(label,rows,tails)
    return rows,tails


def _read(prefix,suffix):
    return list(csv.DictReader(Path(str(prefix)+suffix).read_text().splitlines()))


def _csv_text(rows):
    out=io.StringIO();writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)
    return out.getvalue()


def assemble_fine():
    raw=ROOT/'data/raw/p4';history=raw/'history/interrupted_complex_fine_v1'
    original=history/'complex_A_fine';manifest=json.loads((history/'interruption_manifest.json').read_text())
    if manifest['completed_nodes']!=list(range(40)) or manifest['expected_total_nodes']!=64:
        raise ValueError('unexpected preserved interruption inventory')
    for name,digest in manifest['files'].items():
        if hashlib.sha256((history/name).read_bytes()).hexdigest()!=digest:raise ValueError('preserved original file hash mismatch')
    versions=raw/'complex_resume_source_v1'
    version_manifest=json.loads((versions/'provenance.json').read_text())
    for record in version_manifest['files'].values():
        if hashlib.sha256((ROOT/record['archive']).read_bytes()).hexdigest()!=record['sha256']:
            raise ValueError('archived resumed source version hash mismatch')
    old=(history/'p4_complex_kernel.jl').read_text();current=(versions/'p4_complex_kernel.jl').read_text()
    physical_body=lambda s:s.split('function gauss_rule',1)[1].split('function main',1)[0]
    if physical_body(old)!=physical_body(current):raise ValueError('resumed physical integration program changed')
    prefixes=[original]+[raw/f'complex_A_fine_nodes{a}_{b}' for a,b in ((40,47),(48,55),(56,63))]
    channels=[];tails=[];lineage=[];known_resources=[]
    for index,prefix in enumerate(prefixes):
        metadata=Path(str(prefix)+'_metadata.txt')
        with mp.workdps(150):validate_metadata('fine',metadata.read_text())
        if index:
            resource_path=Path(str(prefix)+'_resources.json')
            if not resource_path.is_file():raise ValueError('resume chunk has no terminal resource record')
            resource=json.loads(resource_path.read_text())
            if resource['returncode']!=0:raise ValueError('resume chunk did not finish successfully')
            for name,digest in resource['input_sha256'].items():
                version=version_manifest['files'].get(name)
                if version is None or version['sha256']!=digest:raise ValueError('resumed executable input hash mismatch')
            known_resources.append(resource)
        rows=_read(prefix,'_channels.csv');tt=_read(prefix,'_tails.csv')
        expected=list(range(40)) if index==0 else list(range(40+8*(index-1),48+8*(index-1)))
        if sorted({int(r['node']) for r in rows})!=expected:raise ValueError('unexpected chunk node window')
        channels.append(rows);tails.append(tt)
        paths=[Path(str(prefix)+suffix) for suffix in ('_channels.csv','_tails.csv','_metadata.txt')]
        lineage.append(dict(prefix=str(prefix.relative_to(ROOT)),nodes=expected,input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}))
    rows,tt=merge_records('fine',channels,tails)
    output=raw/'complex_A_fine'
    # Original output is already preserved and hash-checked above. Publish only
    # after every source/window/resource and full-grid validation has passed.
    outputs={Path(str(output)+'_channels.csv'):_csv_text(rows),Path(str(output)+'_tails.csv'):_csv_text(tt),
             Path(str(output)+'_metadata.txt'):Path(str(original)+'_metadata.txt').read_text()+'assembly=preserved_nodes0_39_plus_terminal_resume_chunks40_63\n'}
    for path,body in outputs.items():
        temp=path.with_suffix(path.suffix+'.assembly_tmp');temp.write_text(body);temp.replace(path)
    result=dict(status='ASSEMBLED_ALL64_ACTUAL_FINE_NODES_NOT_INTERVAL_CERTIFIED',node_count=64,channel_rows=len(rows),tail_rows=len(tt),
                lineage=lineage,physical_program_changed=False,original_resource_accounting='unavailable; original session terminated without terminal record',
                completed_resume_resources=known_resources,
                output_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in outputs},
                assembler_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (raw/'complex_A_fine_assembly.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('status','node_count','channel_rows','tail_rows')},indent=2))


if __name__=='__main__':assemble_fine()
