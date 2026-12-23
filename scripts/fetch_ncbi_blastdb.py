#!/usr/bin/env python3
"""
scripts/fetch_ncbi_blastdb.py
Zero-dependency Python helper to download and decompress pre-formatted NCBI BLAST databases
via update_blastdb.pl from NCBI BLAST+.

Supported databases:
- ref_viruses_rep_genomes: ~250 MB download, ~600 MB uncompressed
- 16S_ribosomal_RNA: ~15 MB download, ~40 MB uncompressed
- refseq_select_rna: ~8 GB download, ~18 GB uncompressed
- vector (UniVec): ~1 MB download, ~3 MB uncompressed
- pdbnt: ~150 MB download, ~450 MB uncompressed
"""

import sys
import os
import shutil
import subprocess
import argparse
from pathlib import Path

KNOWN_DATABASES = {
    "ref_viruses_rep_genomes": {
        "title": "NCBI RefSeq Viral Representative Genomes",
        "download_size": "~250 MB",
        "disk_size": "~600 MB",
        "description": "Representative viral genomes from NCBI RefSeq collection",
        "source": "NCBI BLAST DB v5 catalog (ftp://ftp.ncbi.nlm.nih.gov/blast/db/)",
    },
    "16S_ribosomal_RNA": {
        "title": "Targeted Loci 16S Ribosomal RNA",
        "download_size": "~15 MB",
        "disk_size": "~40 MB",
        "description": "Bacterial and archaeal 16S ribosomal RNA sequences",
        "source": "NCBI BLAST DB v5 catalog (ftp://ftp.ncbi.nlm.nih.gov/blast/db/)",
    },
    "refseq_select_rna": {
        "title": "RefSeq Select RNA",
        "download_size": "~8 GB",
        "disk_size": "~18 GB",
        "description": "Curated representative RNA transcripts for human and model organisms",
        "source": "NCBI BLAST DB v5 catalog (ftp://ftp.ncbi.nlm.nih.gov/blast/db/)",
    },
    "vector": {
        "title": "UniVec Vector Contamination Database",
        "download_size": "~1 MB",
        "disk_size": "~3 MB",
        "description": "Screening database of cloning vectors and sequencing adapters",
        "source": "NCBI BLAST DB UniVec (ftp://ftp.ncbi.nlm.nih.gov/pub/UniVec/)",
    },
    "pdbnt": {
        "title": "PDB Nucleotide Sequences",
        "download_size": "~150 MB",
        "disk_size": "~450 MB",
        "description": "Nucleotide sequences from the Protein Data Bank",
        "source": "NCBI BLAST DB v5 catalog (ftp://ftp.ncbi.nlm.nih.gov/blast/db/)",
    }
}

def check_update_blastdb_tool():
    tool = shutil.which("update_blastdb.pl") or shutil.which("update_blastdb")
    if not tool:
        print("[!] 'update_blastdb.pl' / 'update_blastdb' bulunamadı / not found in PATH.", file=sys.stderr)
        print("\nNCBI BLAST+ paketini yüklemek için aşağıdaki adımları uygulayınız:", file=sys.stderr)
        print("  - Ubuntu / Debian : sudo apt-get update && sudo apt-get install -y ncbi-blast+", file=sys.stderr)
        print("  - macOS (Homebrew): brew install blast", file=sys.stderr)
        print("  - Conda / Mamba   : conda install -c bioconda blast", file=sys.stderr)
        print("  - Windows         : https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/", file=sys.stderr)
        return None
    return tool

def main():
    parser = argparse.ArgumentParser(
        description="NCBI BLAST+ veritabanı indirici (update_blastdb.pl sarmalayıcısı)"
    )
    parser.add_argument(
        "--db",
        type=str,
        help="İndirilecek veritabanı adı (örn. ref_viruses_rep_genomes, 16S_ribosomal_RNA, refseq_select_rna, vector, pdbnt)"
    )
    parser.add_argument(
        "--dir",
        type=str,
        default="data",
        help="Veritabanının kaydedileceği hedef dizin (Varsayılan: 'data')"
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="Desteklenen popüler veritabanlarını ve tahmini disk boyutlarını listeler"
    )
    parser.add_argument(
        "--yes", "-y",
        action="store_true",
        help="İndirme öncesi disk boyutu onay istemini atla"
    )

    args = parser.parse_args()

    if args.list:
        print("\nDesteklenen Popüler NCBI BLAST+ Veritabanları:")
        print("=" * 80)
        for name, info in KNOWN_DATABASES.items():
            print(f"  • {name:<26} | İndirme: {info['download_size']:<8} | Disk: {info['disk_size']:<8}")
            print(f"    Tanım : {info['title']} - {info['description']}")
            print(f"    Kaynak: {info['source']}")
            print("-" * 80)
        print()
        return 0

    if not args.db:
        parser.print_help()
        print("\n[!] Lütfen indirmek istediğiniz veritabanını --db ile belirtiniz veya --list ile seçenekleri inceleyiniz.")
        return 1

    tool = check_update_blastdb_tool()
    if not tool:
        return 1

    db_name = args.db.strip()
    out_dir = Path(args.dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    info = KNOWN_DATABASES.get(db_name)
    print("\n========================================================")
    print("  NCBI BLAST+ Veritabanı İndirici")
    print("========================================================")
    print(f"Veritabanı  : {db_name}")
    if info:
        print(f"Başlık      : {info['title']}")
        print(f"Tanım       : {info['description']}")
        print(f"İndirme Boyutu: {info['download_size']}")
        print(f"Tahmini Disk : {info['disk_size']}")
    else:
        print("Bilgi       : Özel / Liste dışı NCBI veritabanı")
    print(f"Hedef Dizin : {out_dir}")
    print("========================================================")

    if not args.yes:
        prompt = input("\nİndirme ve açma işlemini başlatmak istiyor musunuz? [E/h]: ").strip().lower()
        if prompt not in ("e", "evet", "y", "yes", ""):
            print("İşlem iptal edildi.")
            return 0

    cmd = [
        tool,
        "--decompress",
        "--blastdb_dir", str(out_dir),
        db_name
    ]

    print(f"\nKomut çalıştırılıyor: {' '.join(cmd)}\n")
    try:
        ret = subprocess.run(cmd, check=True)
        print("\n[✓] Veritabanı başarıyla indirildi ve açıldı!")
        print(f"Dizin: {out_dir}\n")
        return ret.returncode
    except subprocess.CalledProcessError as e:
        print(f"\n[✗] İndirme işlemi hata ile sonlandı (çıkış kodu: {e.returncode})", file=sys.stderr)
        return e.returncode

if __name__ == "__main__":
    sys.exit(main())
