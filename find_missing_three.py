#!/usr/bin/env python3
"""
Targeted search for the 3 missing species with alternate names
"""

from Bio import Entrez, SeqIO
import time
import warnings
warnings.filterwarnings('ignore')

Entrez.email = "royyoshitha@gmail.com"

def get_sequence_from_id(seq_id, species_name):
    """Fetch and validate a sequence"""
    try:
        handle = Entrez.efetch(db="nucleotide", id=seq_id, rettype="fasta", retmode="text")
        content = handle.read()
        handle.close()
        
        from io import StringIO
        seq_handle = StringIO(content)
        seq_record = SeqIO.read(seq_handle, "fasta")
        
        if 100 <= len(seq_record.seq) <= 10000:
            seq_record.id = species_name.replace(" ", "_")
            seq_record.description = f"{species_name}"
            return seq_record
    except:
        pass
    return None

def search_with_alternates(original_name, alternate_names):
    """Search using original and alternate names"""
    
    all_names = [original_name] + alternate_names
    
    for name in all_names:
        print(f"  Trying: {name}...", end=" ")
        
        queries = [
            f'({name}[Organism]) AND 16S',
            f'{name} AND 16S ribosomal',
            f'({name}[Organism]) AND mitochondrion',
            f'{name} mitochondrial genome',
            f'{name} rRNA',
        ]
        
        for query in queries:
            try:
                handle = Entrez.esearch(db="nucleotide", term=query, retmax=10)
                record = Entrez.read(handle)
                handle.close()
                
                if record["IdList"]:
                    for seq_id in record["IdList"][:5]:
                        seq = get_sequence_from_id(seq_id, original_name)
                        if seq:
                            print(f"✓ FOUND! {len(seq.seq)}bp")
                            return seq
                
                time.sleep(0.3)
            except:
                continue
        
        print("✗")
    
    return None

def main():
    print("\n" + "="*70)
    print("TARGETED SEARCH FOR 3 MISSING SPECIES")
    print("="*70 + "\n")
    
    # Species with their alternate names/synonyms
    targets = [
        ("Leucocarbo bougainvilliorum", [
            "Phalacrocorax bougainvilliorum",
            "Phalacrocorax bougainvillii",
            "Guanay Cormorant",
            "Leucocarbo bougainvillii"
        ]),
        ("Anastomus lamelligerus", [
            "Anastomus lamelligerus lamelligerus",
            "African Openbill",
            "Anastomus"
        ]),
        ("Melanitta deglandi", [
            "Melanitta fusca deglandi",
            "White-winged Scoter",
            "Melanitta fusca",
            "Melanitta perspicillata"
        ])
    ]
    
    found_sequences = []
    
    for original, alternates in targets:
        print(f"\n[Searching] {original}")
        seq = search_with_alternates(original, alternates)
        if seq:
            found_sequences.append(seq)
        else:
            print(f"  ✗ Could not find any sequence for {original}")
    
    # Save found sequences
    if found_sequences:
        print("\n" + "="*70)
        print(f"✓ Found {len(found_sequences)}/3 sequences")
        print("="*70)
        
        # Append to existing file
        with open("16s_sequences.fasta", 'a') as f:
            SeqIO.write(found_sequences, f, "fasta")
        
        print(f"✓ Appended to 16s_sequences.fasta")
        print(f"✓ Total sequences now: {304 + len(found_sequences)}/307")
    else:
        print("\n✗ Could not find any of the 3 missing species")
    
    print("\n")

if __name__ == "__main__":
    main()
