#!/usr/bin/env python3
"""
Versión SENCILLA del programa extract_genes.py
Cumple:
- argparse
- load_fasta()
- parse_gff()
- extract_gene_seqs()
- Extraer genes de un GFF usando un FASTA
- Filtro opcional --min-length
"""

import argparse


def load_fasta(path):
    """Carga un FASTA sencillo en un diccionario {id: secuencia}."""
    seqs = {}
    current = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                current = line[1:].split()[0]
                seqs[current] = []
            else:
                seqs[current].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def parse_gff(path):
    """Lee un GFF y regresa una lista de genes con id, coords y strand."""
    genes = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            campos = line.strip().split("	")
            if len(campos) != 9:
                continue
            seqid, src, feature, start, end, sc, strand, ph, attrs = campos
            if feature != "gene":
                continue
            gene_id = None
            for item in attrs.split(";"):
                if item.startswith("ID="):
                    gene_id = item[3:]
            if gene_id:
                genes.append({
                    "id": gene_id,
                    "seqid": seqid,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand
                })
    return genes


def reverse_complement(seq):
    tabla = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(tabla)[::-1]


def extract_gene_seqs(fasta, genes, min_len=None):
    """Extrae secuencias de genes según coords del GFF."""
    out = {}
    for g in genes:
        chrom = g["seqid"]
        if chrom not in fasta:
            continue

        start, end = g["start"], g["end"]
        length = end - start + 1
        if min_len and length < min_len:
            continue

        seq = fasta[chrom][start-1:end]
        if g["strand"] == "-":
            seq = reverse_complement(seq)

        out[g["id"]] = {
            "seq": seq,
            "coords": (start, end),
            "strand": g["strand"]
        }
    return out


def main():
    parser = argparse.ArgumentParser(description="Extraer genes desde GFF + FASTA")
    parser.add_argument("--gff", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-length", type=int, default=None)

    args = parser.parse_args()

    fasta = load_fasta(args.fasta)
    genes = parse_gff(args.gff)
    extraidos = extract_gene_seqs(fasta, genes, args.min_length)

    with open(args.output, "w") as out:
        for gene_id, info in extraidos.items():
            s, e = info["coords"]
            st = info["strand"]
            out.write(f">{gene_id} gene_coords={s}-{e} strand={st}\n")
            out.write(info["seq"] + "\n")


if __name__ == "__main__":
    main()
