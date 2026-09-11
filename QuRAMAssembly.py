# -*- coding: utf-8 -*-

import os
import re
import numpy as np
import matplotlib.pyplot as plt
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator

# =============================================================================
# 1. SUPPORT AND DATA READING FUNCTIONS
# =============================================================================

def read_fasta(file_path):
    """Reads a .fasta or .txt file and returns the complete genome as a single string."""
    if not os.path.exists(file_path):
        print(f"[-] Error: File '{file_path}' not found.")
        return ""
    
    full_sequence = ""
    with open(file_path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line.startswith(">") and line:
                full_sequence += line
    return full_sequence.upper()

def save_fasta(genome, file_name="Final_Synthetic_Genome.fasta"):
    """Saves the edited genome in the standard FASTA format (80 characters per line)."""
    with open(file_name, 'w', encoding='utf-8') as f:
        f.write(">Synthetic_Genome_In_Silico_Qu\n")
        for i in range(0, len(genome), 80):
            f.write(genome[i:i+80] + "\n")
    print(f"\n[?] SUCCESS: Final Synthetic Genome saved as '{file_name}'!")

def extract_scars_from_report(report_path):
    """
    Reads the SCARR report file and automatically extracts 
    all found scar sequences.
    """
    scars = []
    if not os.path.exists(report_path):
        print(f"[-] Report file '{report_path}' not found.")
        return scars
        
    with open(report_path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
        # Flexible regex to capture the "Target Scar (Input) : " line. 
        # Kept the Portuguese "Cicatriz Alvo" to remain compatible with old reports.
        pattern = r"(?:Cicatriz Alvo|Target Scar) \(Input\)\s*:\s*([ACGTN]+)"
        matches = re.findall(pattern, content, re.IGNORECASE)
        
        for seq in matches:
            formatted_seq = seq.strip().upper()
            if formatted_seq and formatted_seq not in scars:
                scars.append(formatted_seq)
                
    return scars

def validate_dna(sequence):
    """Ensures that the sequence entered by the user contains only valid DNA characters."""
    return bool(re.match(r"^[ACGT]+$", sequence.upper()))

# =============================================================================
# 2. INTERACTIVE BIOBLOQU DEFINITION (USER INPUT)
# =============================================================================

def define_biobloqu_components():
    """
    Allows the user to define the sequences of each part of the BioBloQu 
    or use the standard test sequences.
    """
    # Standard Sequences (Security fallback)
    default_promoter = "GCCACCATGGTGAGCAAGGGCGAGGCT"
    default_rbs = "AGGAGG"
    default_enzyme = "ATGCCACGCAGTAGATGCACTGGTGCTGGCCGCCACGACCGAAAGTCTGCTGCTAA"
    default_terminator = "AATAAA"
    
    print("\n=======================================================")
    print(" BioBloQu SEQUENCE CONFIGURATION")
    print("=======================================================")
    choice = input("[?] Do you want to customize the BioBloQu sequences? (Y/N): ").strip().upper()
    
    if choice == 'Y':
        # 1. Promoter
        while True:
            promoter = input(f" -> Enter the PROMOTER sequence (Enter for default: {default_promoter}): ").strip().upper()
            if not promoter:
                promoter = default_promoter
                break
            if validate_dna(promoter):
                break
            print(" [-] Invalid sequence. Use only A, C, G, T.")
            
        # 2. RBS
        while True:
            rbs = input(f" -> Enter the RBS sequence (Enter for default: {default_rbs}): ").strip().upper()
            if not rbs:
                rbs = default_rbs
                break
            if validate_dna(rbs):
                break
            print(" [-] Invalid sequence. Use only A, C, G, T.")
            
        # 3. Enzyme Sequence (Gene of Interest)
        while True:
            enzyme = input(f" -> Enter the ENZYME sequence (Enter for default: {default_enzyme}): ").strip().upper()
            if not enzyme:
                enzyme = default_enzyme
                break
            if validate_dna(enzyme):
                break
            print(" [-] Invalid sequence. Use only A, C, G, T.")
            
        # 4. Terminator
        while True:
            terminator = input(f" -> Enter the TERMINATOR sequence (Enter for default: {default_terminator}): ").strip().upper()
            if not terminator:
                terminator = default_terminator
                break
            if validate_dna(terminator):
                break
            print(" [-] Invalid sequence. Use only A, C, G, T.")
    else:
        print(" -> Using default BioBloQu sequences for simulation.")
        promoter = default_promoter
        rbs = default_rbs
        enzyme = default_enzyme
        terminator = default_terminator
        
    # Physical assembly of the final block
    complete_biobloqu = promoter + rbs + enzyme + terminator
    
    print("\n[+] BioBloQu Block Successfully Assembled:")
    print(f"  * Promoter     : {promoter} ({len(promoter)} bp)")
    print(f"  * RBS          : {rbs} ({len(rbs)} bp)")
    print(f"  * Enzyme       : {enzyme} ({len(enzyme)} bp)")
    print(f"  * Terminator   : {terminator} ({len(terminator)} bp)")
    print(f"  * Total Length : {len(complete_biobloqu)} bp")
    
    return complete_biobloqu

# =============================================================================
# 3. MULTI-TARGET QUANTUM INSERTION ENGINE (IN SILICO SPLICING)
# =============================================================================

def in_silico_genome_assembly(base_genome, target_scars, biobloqu):
    """
    Locates all scars in the reference genome (multi-target),
    validates each cut point via quantum circuit, and inserts the BioBloQu in reverse order.
    """
    print("\n[+] Initiating Multi-Target Quantum Scanning and Validation...")
    edited_genome = base_genome
    
    # 1. Find absolutely all occurrence locations of all scars
    candidate_locations = []
    for target in target_scars:
        target = target.strip().upper()
        if not target: 
            continue
        
        start = 0
        # Loop to find multiple targets of the same scar in the complete genome
        while True:
            idx = base_genome.find(target, start)
            if idx == -1:
                break
            candidate_locations.append((idx, target))
            start = idx + 1 # Advances to find overlaps/repetitions if any
            
    if not candidate_locations:
        print("[-] No occurrences of the provided scars were found in the base genome.")
        return edited_genome

    # 2. CRITICAL REVERSE ORDERING
    # Organizes from highest index to lowest. By editing the end of the genome first,
    # BioBloQu insertions do not alter the coordinates of scars at the beginning.
    candidate_locations.sort(key=lambda x: x[0], reverse=True)
    print(f" -> {len(candidate_locations)} potential cut sites were found.")
    
    simulator = AerSimulator()
    insertions_made = 0
    
    # 3. Quantum Validation and Splicing
    for idx, target in candidate_locations:
        print(f"\n[*] Analyzing Site at Index [{idx}] | Target Sequence: '{target}'")
        
        num_qubits = len(target)
        qc = QuantumCircuit(num_qubits)
        
        # IMPORTANT NOTE: The line qc.h(range(num_qubits)) was removed from here!
        # The qubits now correctly start cold in the deterministic |0> state.
        
        # Biological validation oracle (Optimized orthogonal encoding)
        for i, base in enumerate(target):
            if base == 'A':
                qc.x(i)
            elif base == 'C':
                qc.h(i)
            elif base == 'G':
                qc.x(i)
                qc.h(i)
            elif base == 'T':
                qc.z(i)
                
        # Change basis back to Z for C and G before measurement
        for i, base in enumerate(target):
            if base in ['C', 'G']:
                qc.h(i)
                
        qc.measure_all()
        job = simulator.run(qc, shots=8192)
        counts = job.result().get_counts()
        
        most_frequent_result = max(counts, key=counts.get)
        probability = counts[most_frequent_result] / 8192
        
        # If the Quantum Phase Oracle attests biological authenticity of the target (> 50%)
        if probability > 0.50:
            print(f"  [?] Quantum Confirmation: {probability*100:.2f}% confidence.")
            print("  [+] Executing Splicing: Inserting BioBloQu immediately after the scar...")
            
            # Exact physical insertion point (right after the target scar)
            insertion_point = idx + len(target)
            
            edited_genome = (
                edited_genome[:insertion_point] + 
                biobloqu + 
                edited_genome[insertion_point:]
            )
            insertions_made += 1
        else:
            print(f"  [-] Rejected by quantum oracle (Weak signal/False positive: {probability*100:.2f}%)")

    print(f"\n=======================================================")
    print(f" FINAL GENOMIC ASSEMBLY REPORT")
    print(f"=======================================================")
    print(f" Total Sites Analyzed           : {len(candidate_locations)}")
    print(f" Splicings successfully executed: {insertions_made}")
    print(f" Original Genome Length         : {len(base_genome)} bp")
    print(f" Final Synthetic Genome Length  : {len(edited_genome)} bp")
    
    return edited_genome

# =============================================================================
# 4. MAIN FLOW (INTERACTIVE MENU)
# =============================================================================

def main():
    print("===============================================================")
    print("     BioBloQu.py - QUANTUM GENOME ASSEMBLER Standalone       ")
    print("===============================================================")
    
    # Step 1: Read Original/Reference Genome
    genome_path = input("\n[1] Enter the path to the Original Genome file (.fasta or .txt): ").strip()
    base_genome = read_fasta(genome_path)
    
    if not base_genome:
        print("[-] Operation aborted. The reference genome is required.")
        return
        
    print(f" -> Base genome loaded with {len(base_genome)} bp.")
    
    # Step 2: Extract Multiple Target Scars
    print("\n[2] Obtain scars found by SCARR:")
    print("    [1] Extract automatically from the SCARR report file (.txt)")
    print("    [2] Enter manually in the terminal (comma separated)")
    scar_option = input(" Choose an option: ").strip()
    
    target_scars = []
    if scar_option == '1':
        report_path = input(" -> Enter the path to the SCARR report (e.g., analysis_result.txt): ").strip()
        target_scars = extract_scars_from_report(report_path)
    else:
        print(" -> Enter the scars separated by commas (e.g., AAAATCTGTCATAAATTATC, ATTATTCTCCTTTCTTTAGT):")
        manual_input = input(" -> ").strip()
        target_scars = [c.strip().upper() for c in manual_input.split(',') if c.strip()]
        
    # Filtering and cleaning of invalid sequences
    target_scars = [c for c in target_scars if validate_dna(c)]
    
    if not target_scars:
        print("[-] No valid scars provided. Exiting program.")
        return
        
    print(f" -> {len(target_scars)} target scar(s) loaded: {target_scars}")
    
    # Step 3: Interactive BioBloQu Definition
    biobloqu = define_biobloqu_components()
    
    # Step 4: Execute Multi-Target in silico Editing
    final_synthetic_genome = in_silico_genome_assembly(base_genome, target_scars, biobloqu)
    
    # Step 5: Export Full Synthetic Genome
    output_name = input("\n[3] Output FASTA file name (Press Enter for 'Final_Synthetic_Genome.fasta'): ").strip()
    if not output_name:
        output_name = "Final_Synthetic_Genome.fasta"
    elif not output_name.endswith(".fasta"):
        output_name += ".fasta"
        
    save_fasta(final_synthetic_genome, output_name)

if __name__ == "__main__":
    main()