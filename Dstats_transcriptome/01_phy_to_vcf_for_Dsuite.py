#!/usr/bin/env python3
import sys
from pathlib import Path

if len(sys.argv) != 4:
    print("Usage: python3 01_phy_to_vcf_for_Dsuite.py <concat.phy> <partitions.tsv> <out.vcf>")
    sys.exit(1)

phy_file = Path(sys.argv[1])
part_file = Path(sys.argv[2])
out_vcf = Path(sys.argv[3])

VALID = set(["A", "C", "G", "T"])


def read_sequential_phylip(path):
    with open(path) as f:
        header = f.readline().strip().split()
        if len(header) < 2:
            raise ValueError("Bad PHYLIP header")

        nseq = int(header[0])
        seqlen = int(header[1])

        records = []

        for i in range(nseq):
            line = f.readline()
            while line and not line.strip():
                line = f.readline()

            if not line:
                raise ValueError("Unexpected end of file while reading sequence {}".format(i + 1))

            parts = line.strip().split()
            if len(parts) < 2:
                raise ValueError("Bad sequence line: {}".format(line[:100]))

            name = parts[0]
            seq = "".join(parts[1:]).upper()

            while len(seq) < seqlen:
                nxt = f.readline()
                if not nxt:
                    break
                if not nxt.strip():
                    continue
                seq += "".join(nxt.strip().split()).upper()

            if len(seq) != seqlen:
                raise ValueError(
                    "Sequence length mismatch for {}: {} != {}".format(name, len(seq), seqlen)
                )

            records.append((name, seq))

        if len(records) != nseq:
            raise ValueError("Read {} sequences, expected {}".format(len(records), nseq))

    return records, seqlen


def read_partitions(path):
    parts = []
    with open(path) as f:
        header = f.readline()
        for line in f:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                raise ValueError("Bad partition line: {}".format(line.strip()))
            og = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            length = int(fields[3])

            if end - start + 1 != length:
                raise ValueError(
                    "Partition length mismatch for {}: start={}, end={}, length={}".format(
                        og, start, end, length
                    )
                )

            parts.append((og, start, end, length))
    return parts


records, seqlen = read_sequential_phylip(phy_file)
samples = [x[0] for x in records]
seqs = {name: seq for name, seq in records}
parts = read_partitions(part_file)

if "leersia" not in samples:
    raise ValueError("Outgroup sample 'leersia' not found in PHYLIP sample names")

leersia_index = samples.index("leersia")

stats = {
    "total_sites": 0,
    "skipped_missing_or_ambiguous": 0,
    "monomorphic": 0,
    "multiallelic": 0,
    "biallelic_snps_written": 0,
}

out_vcf.parent.mkdir(parents=True, exist_ok=True)

with open(out_vcf, "w") as out:
    out.write("##fileformat=VCFv4.2\n")
    out.write("##source=concat_phylip_to_vcf_for_Dsuite\n")
    out.write("##INFO=<ID=OG,Number=1,Type=String,Description=\"Orthogroup ID\">\n")
    out.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Pseudo-diploid genotype converted from alignment base\">\n")
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
    out.write("\t".join(samples))
    out.write("\n")

    for og, start, end, length in parts:
        for global_pos in range(start - 1, end):
            stats["total_sites"] += 1

            bases = [seqs[s][global_pos] for s in samples]

            if any(b not in VALID for b in bases):
                stats["skipped_missing_or_ambiguous"] += 1
                continue

            alleles = []
            for b in bases:
                if b not in alleles:
                    alleles.append(b)

            if len(alleles) == 1:
                stats["monomorphic"] += 1
                continue

            if len(alleles) > 2:
                stats["multiallelic"] += 1
                continue

            ref = bases[leersia_index]
            alt_list = [a for a in alleles if a != ref]

            if len(alt_list) != 1:
                stats["multiallelic"] += 1
                continue

            alt = alt_list[0]

            genotypes = []
            for b in bases:
                if b == ref:
                    genotypes.append("0/0")
                elif b == alt:
                    genotypes.append("1/1")
                else:
                    genotypes.append("./.")

            local_pos = global_pos - (start - 1) + 1

            out.write("{}\t{}\t.\t{}\t{}\t.\tPASS\tOG={}\tGT\t{}\n".format(
                og,
                local_pos,
                ref,
                alt,
                og,
                "\t".join(genotypes)
            ))

            stats["biallelic_snps_written"] += 1

summary_file = Path(str(out_vcf) + ".summary.txt")

with open(summary_file, "w") as s:
    s.write("Input PHYLIP: {}\n".format(phy_file))
    s.write("Input partitions: {}\n".format(part_file))
    s.write("Output VCF: {}\n".format(out_vcf))
    s.write("Sample number: {}\n".format(len(samples)))
    s.write("Alignment length: {}\n".format(seqlen))
    s.write("\nSamples:\n")
    for sample in samples:
        s.write("{}\n".format(sample))
    s.write("\nSite statistics:\n")
    for key in ["total_sites", "skipped_missing_or_ambiguous", "monomorphic", "multiallelic", "biallelic_snps_written"]:
        s.write("{}\t{}\n".format(key, stats[key]))

print("Done.")
print("Output VCF: {}".format(out_vcf))
print("Summary: {}".format(summary_file))
for key in ["total_sites", "skipped_missing_or_ambiguous", "monomorphic", "multiallelic", "biallelic_snps_written"]:
    print("{}: {}".format(key, stats[key]))
