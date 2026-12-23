#!/usr/bin/env python3
"""
scripts/download_sample_data.py
Downloads real genomic datasets from NCBI RefSeq via E-utilities over HTTPS,
with polite rate limiting (<= 3 req/sec). Falls back to make_synthetic_db.py
if the network is unavailable.
"""

import os
import sys
import time
import socket
import subprocess
import urllib.request
import urllib.error
from pathlib import Path

# Enforce strict socket-level timeout for DNS & connect
socket.setdefaulttimeout(4)

# NCBI E-utilities base URL

EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# RefSeq viral accession numbers (~50 assorted viral genomes)
VIRAL_ACCESSIONS = [
    "NC_001416.1", "NC_001422.1", "NC_001477.1", "NC_001563.2", "NC_001716.2",
    "NC_001802.1", "NC_001806.2", "NC_001929.1", "NC_001959.1", "NC_002180.1",
    "NC_002549.1", "NC_002645.1", "NC_003310.1", "NC_003977.2", "NC_004102.1",
    "NC_004162.2", "NC_004718.3", "NC_005831.2", "NC_006273.2", "NC_006998.1",
    "NC_007005.1", "NC_007605.1", "NC_008030.1", "NC_008725.1", "NC_009334.1",
    "NC_009899.1", "NC_010153.1", "NC_010956.1", "NC_011202.1", "NC_011203.1",
    "NC_011550.1", "NC_011800.1", "NC_012532.1", "NC_012959.1", "NC_013114.1",
    "NC_014336.1", "NC_014470.1", "NC_015325.1", "NC_015450.1", "NC_015523.1",
    "NC_015524.1", "NC_016081.1", "NC_016996.1", "NC_017255.1", "NC_017978.1",
    "NC_018284.1", "NC_018464.1", "NC_019028.1", "NC_019490.1", "NC_020081.1"
]

def fetch_ncbi_fasta(acc: str, timeout: int = 5) -> str:
    """Fetches FASTA record from NCBI Entrez with timeout and user agent."""
    url = f"{EFETCH_URL}?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    req = urllib.request.Request(
        url,
        headers={'User-Agent': 'blastcpp-downloader/0.1.0 (academic-graduation-project)'}
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode('utf-8')


def download_datasets(data_dir: Path) -> bool:
    """Attempts to download sample genomic datasets from NCBI."""
    print("Connecting to NCBI E-utilities (https://eutils.ncbi.nlm.nih.gov)...")

    # 1. Lambda Phage (NC_001416.1)
    lambda_file = data_dir / 'lambda_phage.fasta'
    print("  Fetching Enterobacteria phage lambda (NC_001416.1)...")
    try:
        content = fetch_ncbi_fasta("NC_001416.1")
        if not content.startswith('>'):
            raise ValueError("Invalid FASTA response from NCBI")
        with open(lambda_file, 'w', encoding='utf-8') as f:
            f.write(content)
        print(f"  ✓ Saved {lambda_file.name} ({len(content):,} bytes)")
    except Exception as e:
        print(f"  ✗ Failed to fetch NC_001416.1: {e}")
        return False

    time.sleep(0.35) # Respect NCBI rate limit (<= 3 req/sec)

    # 2. E. coli K-12 MG1655 (NC_000913.3)
    ecoli_file = data_dir / 'ecoli_mg1655.fasta'
    print("  Fetching Escherichia coli str. K-12 MG1655 (NC_000913.3)...")
    try:
        content = fetch_ncbi_fasta("NC_000913.3", timeout=30)
        if not content.startswith('>'):
            raise ValueError("Invalid FASTA response from NCBI")
        with open(ecoli_file, 'w', encoding='utf-8') as f:
            f.write(content)
        print(f"  ✓ Saved {ecoli_file.name} ({len(content):,} bytes)")
    except Exception as e:
        print(f"  ✗ Failed to fetch NC_000913.3: {e}")
        return False

    time.sleep(0.35)

    # 3. Assorted RefSeq Viral Genomes (~50 accessions)
    viruses_file = data_dir / 'viruses.fasta'
    print(f"  Fetching {len(VIRAL_ACCESSIONS)} viral genomes for multi-record database...")
    try:
        # Fetch in batches of 20
        batch_size = 20
        all_viral_fasta = []
        for i in range(0, len(VIRAL_ACCESSIONS), batch_size):
            batch = VIRAL_ACCESSIONS[i:i+batch_size]
            batch_id_str = ','.join(batch)
            content = fetch_ncbi_fasta(batch_id_str, timeout=25)
            all_viral_fasta.append(content.strip())
            print(f"    - Downloaded batch {i//batch_size + 1}/{(len(VIRAL_ACCESSIONS)+batch_size-1)//batch_size}")
            time.sleep(0.35)

        with open(viruses_file, 'w', encoding='utf-8') as f:
            f.write('\n\n'.join(all_viral_fasta) + '\n')
        print(f"  ✓ Saved {viruses_file.name} ({viruses_file.stat().st_size:,} bytes)")
    except Exception as e:
        print(f"  ✗ Failed to fetch viral accessions: {e}")
        return False

    return True

def main():
    root_dir = Path(__file__).resolve().parent.parent
    data_dir = root_dir / 'data'
    data_dir.mkdir(exist_ok=True)

    success = False
    try:
        success = download_datasets(data_dir)
    except Exception as e:
        print(f"\nNetwork error during NCBI download: {e}")
        success = False

    if not success:
        print("\n[FALLBACK] Network download failed or unavailable. Generating synthetic databases...")
        synthetic_script = root_dir / 'scripts' / 'make_synthetic_db.py'
        subprocess.run([sys.executable, str(synthetic_script)], check=True)
        return

    # Build indexes with blastcpp makedb
    blastcpp_bin = root_dir / 'build' / 'blastcpp'
    if blastcpp_bin.exists():
        print("\nBuilding blastcpp database indexes (.bidx)...")
        for fasta_name in ['lambda_phage.fasta', 'ecoli_mg1655.fasta', 'viruses.fasta']:
            fasta_file = data_dir / fasta_name
            if fasta_file.exists():
                prefix = fasta_file.with_suffix('')
                cmd = [str(blastcpp_bin), 'makedb', '--in', str(fasta_file), '--out', str(prefix), '--word-size', '11']
                print(f"  Running: {' '.join(cmd)}")
                subprocess.run(cmd, check=True)

    print("\nSample dataset download and indexing completed successfully.")

if __name__ == '__main__':
    main()
