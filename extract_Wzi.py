from Bio import SeqIO
import csv

gbk_file = "Klebsiella_pneumoniae_Species_Complex_K.gbk"

mapping = []
wzi_sequences = []

for record in SeqIO.parse(gbk_file, "genbank"):

    kl = "Unknown"
    wzi_seq = "Not_found"
    wzi_start = ""
    wzi_end = ""
    wzi_strand = ""

    genes = [
        feature for feature in record.features
        if feature.type == "CDS"
    ]

    for feature in record.features:

        # Identify KL type
        if feature.type == "source":
            for note in feature.qualifiers.get("note", []):
                if "K locus:" in note:
                    kl = note.split("K locus:")[-1].strip()

        # Identify Wzi CDS
        if feature.type == "CDS":

            gene_name = feature.qualifiers.get("gene", [""])[0]
            product = feature.qualifiers.get("product", [""])[0]

            if gene_name.lower() == "wzi":

                wzi_seq = str(feature.extract(record.seq))
                wzi_start = int(feature.location.start) + 1
                wzi_end = int(feature.location.end)
                wzi_strand = feature.location.strand

                break

    # Add information to mapping table
    mapping.append([
        record.id,
        kl,
        len(genes),
        len(record.seq),
        wzi_start,
        wzi_end,
        wzi_strand,
        wzi_seq
    ])

    # Save Wzi FASTA
    if wzi_seq != "Not_found":

        wzi_sequences.append((kl, wzi_seq))

# Write CSV table
with open("KL_Wzi_mapping.csv", "w", newline="") as f:

    writer = csv.writer(f)

    writer.writerow([
        "Record_ID",
        "KL_type",
        "Genes",
        "Length",
        "Wzi_start",
        "Wzi_end",
        "Wzi_strand",
        "Wzi_CDS"
    ])

    writer.writerows(mapping)

# Write FASTA file
with open("Wzi_reference_sequences.fasta", "w") as f:

    for kl, seq in wzi_sequences:

        f.write(f">{kl}\n")

        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

print("Extraction complete!")
print("Total KL references:", len(mapping))
print("Wzi sequences found:", len(wzi_sequences))
print("Wzi sequences missing:", len(mapping) - len(wzi_sequences))

