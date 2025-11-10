#!/usr/bin/env python3
"""
AGGRESSIVE 16S sequence fetcher - finds sequences for maximum species
Uses multiple databases and very flexible search strategies
"""

import csv
import time
import sys
from Bio import Entrez, SeqIO
import re
import warnings
warnings.filterwarnings('ignore')

Entrez.email = "royyoshitha@gmail.com"

def read_csv_species(csv_file):
    """Read scientific names from column B"""
    species_list = []
    with open(csv_file, 'r', encoding='utf-8') as f:
        reader = csv.reader(f)
        for row in reader:
            if len(row) >= 2 and row[1].strip():
                species_list.append(row[1].strip())
    return species_list

def clean_name(name):
    """Get genus + species only"""
    name = re.sub(r'\s+(domesticus|sp\.|var\.|subsp\.|silvestris|torquatus)', '', name, flags=re.IGNORECASE)
    parts = name.split()
    if len(parts) >= 2:
        return f"{parts[0]} {parts[1]}"
    return name

def get_sequence_from_id(seq_id, species_name):
    """Fetch and validate a sequence"""
    try:
        handle = Entrez.efetch(db="nucleotide", id=seq_id, rettype="fasta", retmode="text")
        content = handle.read()
        handle.close()
        
        # Parse the FASTA
        from io import StringIO
        seq_handle = StringIO(content)
        seq_record = SeqIO.read(seq_handle, "fasta")
        
        # More lenient length check
        if 100 <= len(seq_record.seq) <= 10000:
            seq_record.id = species_name.replace(" ", "_").replace("'", "").replace("(", "").replace(")", "")
            seq_record.description = f"{species_name}"
            return seq_record
    except:
        pass
    return None

def search_ncbi_aggressive(species_name):
    """VERY aggressive search - tries many strategies"""
    
    clean = clean_name(species_name)
    genus = species_name.split()[0]
    
    # MANY search strategies - from specific to broad
    strategies = [
        # Strategy 1: Direct 16S gene searches
        f'({species_name}[Organism]) AND 16S[Gene]',
        f'({clean}[Organism]) AND 16S[Gene]',
        f'{species_name} AND 16S ribosomal',
        f'{clean} AND 16S ribosomal',
        
        # Strategy 2: Mitochondrion with 16S
        f'({species_name}[Organism]) AND mitochondrion AND 16S',
        f'({clean}[Organism]) AND mitochondrion AND 16S',
        
        # Strategy 3: Just mitochondrion (often contains 16S)
        f'({species_name}[Organism]) AND mitochondrion[Filter]',
        f'({clean}[Organism]) AND mitochondrion[Filter]',
        
        # Strategy 4: Complete mitochondrial genome
        f'{species_name} complete mitochondrial genome',
        f'{clean} complete mitochondrial genome',
        
        # Strategy 5: rRNA searches
        f'({species_name}[Organism]) AND rRNA',
        f'({clean}[Organism]) AND rRNA',
        
        # Strategy 6: Genus level searches
        f'({genus}[Organism]) AND 16S[Gene]',
        f'{genus} AND 16S ribosomal RNA',
        
        # Strategy 7: Very broad - any sequence from species
        f'{species_name}[Organism]',
        f'{clean}[Organism]',
    ]
    
    for strategy_idx, query in enumerate(strategies, 1):
        try:
            # Search
            handle = Entrez.esearch(db="nucleotide", term=query, retmax=20)
            record = Entrez.read(handle)
            handle.close()
            
            if record["IdList"]:
                # Check multiple results
                for seq_id in record["IdList"][:10]:
                    seq = get_sequence_from_id(seq_id, species_name)
                    if seq:
                        strategy_name = ["Direct 16S", "Direct 16S clean", "16S ribosomal", "16S rib clean",
                                       "Mito+16S", "Mito+16S clean", "Mitochondrion", "Mito clean",
                                       "Complete genome", "Complete clean", "rRNA", "rRNA clean",
                                       "Genus 16S", "Genus ribosomal", "Any species", "Any clean"][strategy_idx-1]
                        return seq, strategy_name
            
            time.sleep(0.2)  # Small delay between searches
            
        except Exception as e:
            continue
    
    return None, None

def main():
    csv_file = "full_list.csv"
    output_file = "16s_sequences.fasta"
    failed_file = "failed_species.txt"
    
    print("\n" + "="*80)
    print("AGGRESSIVE 16S SEQUENCE RETRIEVAL")
    print("="*80)
    print("Using 16 different search strategies per species")
    print("This will take 2-4 hours but will find maximum sequences!")
    print("="*80 + "\n")
    
    species_list = read_csv_species(csv_file)
    print(f"Found {len(species_list)} species\n")
    
    sequences = []
    failed = []
    
    for i, species in enumerate(species_list, 1):
        print(f"[{i:3d}/{len(species_list)}] {species:<50}", end="", flush=True)
        
        seq, method = search_ncbi_aggressive(species)
        
        if seq:
            sequences.append(seq)
            print(f"✓ [{method}] {len(seq.seq)}bp")
        else:
            failed.append(species)
            print("✗")
        
        time.sleep(0.5)  # Be nice to NCBI
    
    # Save
    print("\n" + "="*80)
    print("RESULTS")
    print("="*80)
    
    if sequences:
        with open(output_file, 'w') as f:
            SeqIO.write(sequences, f, "fasta")
        print(f"✓ Retrieved: {len(sequences)}/{len(species_list)} ({len(sequences)/len(species_list)*100:.1f}%)")
        print(f"✓ File: {output_file}")
    
    if failed:
        with open(failed_file, 'w') as f:
            for sp in failed:
                f.write(sp + "\n")
        print(f"✗ Failed: {len(failed)} species → {failed_file}")
    
    print("="*80 + "\n")
    
    if sequences >= 50:  # Need at least 50 for good tree
        print("✓ Enough sequences for phylogenetic tree!")
        print("\nNext:")
        print("  muscle -in 16s_sequences.fasta -out aligned.fasta")
        print("  raxmlHPC -f a -m GTRGAMMA -p 12345 -x 12345 -# 1000 -s aligned.fasta -n tree")

if __name__ == "__main__":
    main()
