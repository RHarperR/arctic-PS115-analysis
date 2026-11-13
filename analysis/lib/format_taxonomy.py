import re
import sys
import os

try:
	infile=sys.argv[1]
	if not os.path.isfile(infile):
		raise IOError('Input file %s does not exist!'%(infile))
except IndexError:
	raise IndexError("Please provide taxonomy file")



def parse_taxonomy(infile):
	outfile=re.sub(r'\.',r'_formated.',infile)
	fout=open(outfile,'w')
	fout.write('OTUID	Domain	Phylum	Class	Order	Family	Genus	Species\n')
	for line in open(infile).readlines()[1:]:
		[otu,tax,confidence]=re.split(r'\t',line.strip())
		lineage=re.split(r';',tax)
		lineage=list(map(lambda x: re.sub(r'D_\d+__','',x),lineage))
		lineage+=['Unassigned']*(7-len(lineage))
		fout.write('%s\t%s\n'%(otu,'\t'.join(lineage)))
	fout.close()

parse_taxonomy(infile)