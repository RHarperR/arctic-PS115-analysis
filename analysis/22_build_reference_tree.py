"""Rebuild the nine-ASV/16-reference tree from the archived trimmed alignment."""
import argparse,subprocess
from pathlib import Path
from Bio import SeqIO
p=argparse.ArgumentParser();p.add_argument('--fasttree',default='FastTree');p.add_argument('--check',action='store_true');args=p.parse_args()
b=Path(__file__).resolve().parent/'focal_phylogeny'
alignment=b/'nine_asv_16refs_sina_gt01.fasta'
seqs=list(SeqIO.parse(alignment,'fasta'));assert len(seqs)==25 and len({len(s.seq) for s in seqs})==1
if args.check:print('Alignment verified: 25 tips, common aligned length',len(seqs[0].seq))
else:
 result=subprocess.run([args.fasttree,'-nt','-gtr',str(alignment)],capture_output=True,text=True,check=True)
 (b/'nine_asv_fasttree.tree').write_text(result.stdout,encoding='utf-8')
 (b/'fasttree.log').write_text(result.stderr,encoding='utf-8')
