"""Step 2 - Extract per-sample results from the Nanopore wf-metagenomics HTML reports.

Input : data/raw/sequencing/C<n>.html
Output: data/processed/sequencing_samples.json  (genus/species % and diversity per sample)
        reports/02_sequencing_qc.json           aggregate QC counts
QC rule: samples with < 3,000 reads assigned to a bacterial genus fail (the depth the healthy
cohort was rarefied to). Human, viral and unclassified reads are dropped before profiles
are renormalised (genus_bacterial).
Duplicate reports (identical genus tables) are flagged.
"""
import json
from pathlib import Path
import html
import os
import re
def parse(path):
    t=open(path,encoding='utf-8',errors='ignore').read()
    t=re.sub(r'<script.*?</script>','',t,flags=re.S); t=re.sub(r'<style.*?</style>','',t,flags=re.S)
    t=re.sub(r'<[^>]+>',' ',t); t=html.unescape(re.sub(r'\s+',' ',t))
    out={'file':os.path.basename(path)}
    m=re.search(r'Research use only (\d{4}-\d\d-\d\d)',t); out['date']=m.group(1) if m else ''
    m=re.search(r'Unclassified\|Unmapped \(%\) (barcode\d+) ([\d.]+) ([\d.]+) ([\d.]+)',t)
    if m: out['barcode']=m.group(1); out['reads']=int(float(m.group(2))); out['unclass_pct']=float(m.group(4))
    for k,lab in [('shannon','Shannon diversity index'),('richness','Richness'),('simpson','Simpson\'s index'),('evenness','Pielou\'s evenness'),('berger','Berger Parker index')]:
        m=re.search(re.escape(lab)+r' ([\d.]+)',t); out[k]=float(m.group(1)) if m else None
    for rank in ['genus','species']:
        i=t.find('Abundance table for the '+rank+' rank.'); seg=t[i:t.find('Export CSV',i)]
        rows={}
        for n,c in re.findall(r'([A-Z][\w\[\]\.\- ]+?) (\d+\.0) \d+\.0 ',seg):
            w=n.strip().split(' '); name=w[-1] if rank=='genus' else ' '.join(w[-2:])
            rows[name]=rows.get(name,0)+float(c)
        tot=sum(rows.values()) or 1
        out[rank]={k:round(v/tot*100,2) for k,v in sorted(rows.items(),key=lambda x:-x[1])}
    # Bacteria-only genus counts: each table row ends with its lineage (superkingdom first),
    # so human (Eukaryota), viral and unclassified reads can be dropped before renormalising.
    i=t.find('Abundance table for the genus rank.'); seg=t[i:t.find('Export CSV',i)]
    bac, other = {}, {}
    for g,c,sk in re.findall(r'(\S+) (\d+\.0) \d+\.0 (\S+) \S+ ',seg):
        (bac if sk=='Bacteria' else other)[g] = (bac if sk=='Bacteria' else other).get(g,0)+float(c)
    out['genus_bacterial_counts']={k:int(v) for k,v in sorted(bac.items(),key=lambda x:-x[1])}
    nb=sum(bac.values()) or 1
    out['genus_bacterial']={k:round(v/nb*100,3) for k,v in out['genus_bacterial_counts'].items()}
    out['bacterial_reads']=int(sum(bac.values())); out['non_bacterial_reads']=int(sum(other.values()))
    # workflow settings recorded in the report's parameter table
    raw=open(path,encoding='utf-8',errors='ignore').read()
    for k in ('classifier','database_set','min_len','max_len','min_read_qual','exclude_host','min_percent_identity'):
        m=re.search(r'>'+k+r'<[^>]*>\s*<[^>]*>([^<]*)<',raw) or re.search(k+r'</[^>]+>\s*<[^>]+>([^<]*)<',raw)
        out.setdefault('workflow',{})[k]=m.group(1).strip() if m else None
    return out


ROOT = Path(__file__).resolve().parents[1]
MIN_READS = 3000


def main():
    files = sorted((ROOT / "data/raw/sequencing").glob("C*.html"), key=lambda p: int(p.stem[1:]))
    res = [parse(str(p)) for p in files]
    seen = {}
    for s in res:
        s["sample"] = s["file"].split(".")[0]
        key = json.dumps(s["genus"], sort_keys=True) + str(s.get("reads"))
        s["duplicate_of"] = seen.get(key)
        seen.setdefault(key, s["sample"])
        # cutoff on reads assigned to a bacterial genus, so every usable sample can be
        # rarefied to the healthy cohort's 3,000-read depth
        s["qc"] = "duplicate" if s["duplicate_of"] else ("pass" if s.get("bacterial_reads", 0) >= MIN_READS else "fail")
    out = ROOT / "data/processed/sequencing_samples.json"
    out.write_text(json.dumps(res))
    by_run = {}
    for s in res:
        by_run.setdefault(s["date"], {"pass": 0, "fail": 0, "duplicate": 0})[s["qc"]] += 1
    LOW = 10000
    for s in res:
        s["low_reads"] = s["qc"] == "pass" and s.get("reads", 0) < LOW
    out.write_text(json.dumps(res))
    passed = [s for s in res if s["qc"] == "pass"]
    rep = {"report_files": len(res), "by_run_date": by_run,
           "workflow_settings": sorted({json.dumps(s["workflow"], sort_keys=True) for s in res}),
           "non_bacterial_reads_total_usable": sum(s["non_bacterial_reads"] for s in passed),
           "bacterial_reads_total_usable": sum(s["bacterial_reads"] for s in passed),
           "usable_low_reads_under_10000": [s["sample"] for s in passed if s["low_reads"]],
           "usable": sum(s["qc"] == "pass" for s in res),
           "failed": [s["sample"] for s in res if s["qc"] == "fail"],
           "duplicates": {s["sample"]: s["duplicate_of"] for s in res if s["duplicate_of"]}}
    (ROOT / "reports/02_sequencing_qc.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
