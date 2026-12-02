from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from pathlib import Path
import argparse

# -------------------------
# Load metadata
# -------------------------

def rename_tree(treef):
    label_dict = {}

    seqs = {rec.id.split(';')[0]: rec.id for rec in SeqIO.parse("reference/SILVA_bb90.fasta", "fasta")}
    seqspr2 = {rec.id.split(';')[0]: rec.id for rec in SeqIO.parse("reference/PR2_bb97.fasta", "fasta")}

    with open("reference/SILVA_138.2_SSURef_NR99_tax_silva_meta.tsv") as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split('\t')
            accession = parts[0]
            if accession in seqs:
                accession = seqs[accession]
            else:
#                 print(accession)
                continue
            taxonomy = parts[1].replace("(","_").replace(")","").replace(" ","_").replace(":","_").replace(",","_").replace("[","").replace("]","_").replace("/","_")
#             print(taxonomy)
    #         if ";" in taxonomy:
    #             print(taxonomy)
            taxa = taxonomy.split(';')
            # Example: phylum + class
            try:
                short_label = f"{taxa[0][0]}_{taxa[1]}_{taxa[2]}_{taxa[3]}"
            except IndexError:
                short_label = taxonomy.replace(';', '_')
                print("issue:",taxonomy)
            label_dict[accession] = f"{accession.split(';size=')[0]}_c{accession.split(';size=')[1].split(';')[0]}|{short_label}"
    
    with open("reference/pr2_version_5.1.1_SSU_taxo_long_nogu_meta.tsv") as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split('\t')
            accession = parts[0].split("_")[0]
            if accession in seqspr2:
                accession = seqspr2[accession]
            else:
#                 print(accession)
                continue
            taxonomy = parts[1].replace("(","_").replace(")","").replace(" ","_").replace(":","_").replace(",","_").replace("[","").replace("]","_").replace("/","_")
    #         if ";" in taxonomy:
    #             print(taxonomy)
            taxa = taxonomy.split(';')
            # Example: phylum + class
            try:
                short_label = f"{taxa[0][0]}_{taxa[1]}_{taxa[2]}_{taxa[3]}"
            except IndexError:
                short_label = taxonomy.replace(';', '_')
                print("issue:",taxonomy)
            label_dict[accession] = f"{accession.split(';size=')[0]}_c{accession.split(';size=')[1].split(';')[0]}|{short_label}"
    
    
    # -------------------------
    # Load tree
    # -------------------------
#     treef = "PR2_bb99out_mafftm90_1.tree"
    with open(treef) as f:
        tree = f.read()
        
    # -------------------------
    # Rename tips
    # -------------------------
    for old, new in label_dict.items():
        tree = tree.replace(old + ":", new +":")
    
    # -------------------------
    # Write annotated tree
    # -------------------------
    base = Path(treef).with_suffix("")
    
    out_file = f"{base}__annotated.tree"
    
    with open(out_file, "w") as out:
        out.write(tree)
        
def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("treefile")

    args = parser.parse_args()
    rename_tree(args.treefile)

if __name__ == "__main__":
    main()