#!/usr/bin/python3
# python Extract_CoreOTUs.py SWARM_postout_nosingleton.fas CoreOTUs.tsv
#### TO DO BEFORE RUNNING THE SCRIPT ###


__author__ = "Jean-David Grattepanche"
__version__ = "1, Jul 21, 2026"
__email__ = "jeandavid.grattepanche@gmail.com"


import sys
from Bio import SeqIO
from sys import argv

OTUlist = set()

def Extract_OTUs(seqf, OTUlist, outfile):
    with open(outfile,"w+") as output:
        for seq in SeqIO.parse(open(seqf,"r"),"fasta"):
            if seq.id in OTUlist:
                print(seq.description)
                output.write('>'+seq.description+'\n'+str(seq.seq)+'\n')
    output.close()

def main():
    script, seqfile, OTUl = argv
    for n, line in enumerate(open(OTUl,"r")):
        if n != 0:
            OTUlist.add(line.strip().split("\t")[0])
    print(OTUlist)
    outfile = OTUl.rsplit(".",1)[0]+".fasta"
    Extract_OTUs(seqfile, OTUlist, outfile)
main()

##next mafft --thread 16 --addfragments SWARM_postout_nosingleton_core.fasta SILVA_bb90out_mafft.fasta > SABCore_SILVA_aln.fasta