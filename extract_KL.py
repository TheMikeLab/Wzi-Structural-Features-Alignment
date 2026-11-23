from Bio import SeqIO
import csv

gbk_file = "Klebsiella_pneumoniae_Species_Complex_K.gbk"

with open("KL_reference_mapping.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Record_ID", "KL_type", "Genes", "Length"])

    for record in SeqIO.parse(gbk_file, "genbank"):
        kl = "Unknown"

        for feature in record.features:
            if feature.type == "source":
                for note in feature.qualifiers.get("note", []):
                    if "K locus:" in note:
                        kl = note.split("K locus:")[-1].strip()

        genes = [
            feature.qualifiers.get("gene", ["unknown"])[0]
            for feature in record.features
            if feature.type == "CDS"
        ]

        writer.writerow([record.id, kl, len(genes), len(record.seq)])

print("Done! Mapping file generated.")
