# -*- coding: utf-8 -*-
"""
QuRAM_assembly_5.py - Hybrid QRAM Master-Slave Multi-Target In Silico Genome Assembler
Architecture:
- Classical Master: Disk-to-Disk Streaming (16 MB blocks + boundary-safe overlap, O(1) RAM)
  and linear-time 3' -> 5' Reverse Insertion Strategy preserving upstream coordinates.
- Quantum Slave: 9-qubit strictly orthogonal 2-qubit-per-base comparator using genuine
  non-Clifford MCP(pi) phase kickback (zero redundant Hadamard gates) on Qiskit AerSimulator.
- Bio-Safety & Audit: 5-part 100-bp BioBloQu cassette with CDS ORF validation,
  ligation-junction homopolymer alerts, Ideal vs. NISQ NoiseModel benchmark, and OpenQASM export.
- Auto-Bootstrap: Automatic local 'venv' setup with Linux/PEP-668 fallback.
"""

import os
import sys
import shutil
import subprocess
import importlib
import importlib.util


def _pip_install(packages):
    """Installs pip packages with fallback for PEP 668 externally-managed environments."""
    try:
        subprocess.call(
            [sys.executable, "-m", "pip", "install", "--upgrade", "pip"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        subprocess.check_call([sys.executable, "-m", "pip", "install", *packages])
        return
    except subprocess.CalledProcessError:
        pass

    for extra_flags in (["--user"], ["--user", "--break-system-packages"]):
        try:
            subprocess.check_call([sys.executable, "-m", "pip", "install", *extra_flags, *packages])
            return
        except subprocess.CalledProcessError:
            continue

    raise RuntimeError(
        "Automatic pip installation failed. On Debian/Ubuntu Linux, run: "
        "sudo apt install python3-venv && python3 -m venv venv && source venv/bin/activate "
        f"&& pip install {' '.join(packages)}"
    )


def ensure_dependencies(required_packages):
    """
    Verifies required Python packages and bootstraps a local 'venv' when missing.
    Note: `python3-venv` is a Debian/Ubuntu OS package (not a PyPI package); if native
    `venv` is unavailable on Linux, any incomplete venv folder is removed and installation
    falls back cleanly to user-level pip.
    """
    missing = [
        pip_name
        for import_name, pip_name in required_packages
        if importlib.util.find_spec(import_name) is None
    ]
    if not missing:
        return

    in_venv = (sys.prefix != getattr(sys, "base_prefix", sys.prefix))
    already_bootstrapped = os.environ.get("QURAM_BOOTSTRAPPED") == "1"

    if in_venv or already_bootstrapped:
        print(f"[*] Missing libraries detected: {', '.join(missing)}. Installing automatically...")
        _pip_install(missing)
        importlib.invalidate_caches()
        print("[OK] Dependencies installed successfully!\n")
        return

    script_dir = os.path.dirname(os.path.abspath(__file__))
    venv_dir = os.path.join(script_dir, "venv")

    def _find_venv_python(v_dir):
        if os.name == "nt":
            return os.path.join(v_dir, "Scripts", "python.exe")
        for exe in ("python3", "python"):
            candidate = os.path.join(v_dir, "bin", exe)
            if os.path.exists(candidate):
                return candidate
        return os.path.join(v_dir, "bin", "python3")

    venv_python = _find_venv_python(venv_dir)

    try:
        if not os.path.exists(venv_python):
            print(f"[*] Creating local virtual environment at '{venv_dir}'...")
            subprocess.check_call([sys.executable, "-m", "venv", venv_dir])
            venv_python = _find_venv_python(venv_dir)

        # Verify pip is functional inside venv (catches Linux systems missing OS package `python3-venv`)
        subprocess.check_call(
            [venv_python, "-m", "pip", "--version"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        print(f"[*] Switching automatically to virtual environment '{venv_dir}'...")
        env = os.environ.copy()
        env["QURAM_BOOTSTRAPPED"] = "1"
        exit_code = subprocess.call([venv_python, *sys.argv], env=env)
        sys.exit(exit_code)
    except Exception as e:
        if os.path.exists(venv_dir):
            shutil.rmtree(venv_dir, ignore_errors=True)
        print(f"[!] Local 'venv' unavailable ({e}).")
        print("    (Tip on Debian/Ubuntu Linux: install OS package via `sudo apt install python3-venv`.)")
        print("[*] Falling back to direct user-level pip installation...")
        _pip_install(missing)
        importlib.invalidate_caches()


ensure_dependencies([
    ("qiskit", "qiskit"),
    ("qiskit_aer", "qiskit-aer"),
])

import math
import re
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error, ReadoutError

BASE_TO_BITS = {
    'A': '00',
    'C': '01',
    'G': '10',
    'T': '11'
}


# =============================================================================
# 1. UNLIMITED STREAMING I/O & BIOLOGICAL SANITIZATION FUNCTIONS
# =============================================================================

def fasta_block_streamer(file_path, block_size=16 * 1024 * 1024):
    """
    Streams arbitrarily large FASTA/TXT genomes directly from disk in fixed-size blocks
    without loading the whole genome into RAM.
    """
    buffer = []
    current_len = 0
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line or line.startswith('>'):
                continue
            clean = re.sub(r"[^ACGTN]", "", line.strip().upper())
            if not clean:
                continue
            buffer.append(clean)
            current_len += len(clean)
            if current_len >= block_size:
                joined = "".join(buffer)
                yield joined[:block_size]
                remainder = joined[block_size:]
                buffer = [remainder] if remainder else []
                current_len = len(remainder)
        if buffer:
            yield "".join(buffer)


def extract_targets_from_report(report_path):
    """Reads the QuRAM-search report file and automatically extracts all found target sequences."""
    targets = []
    if not os.path.exists(report_path):
        print(f"[-] Report file '{report_path}' not found.")
        return targets

    with open(report_path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
        pattern = r"(?:Cicatriz Alvo|Target Scar|Target) \(Input\)\s*:\s*([ACGTN]+)"
        matches = re.findall(pattern, content, re.IGNORECASE)

        for seq in matches:
            formatted_seq = seq.strip().upper()
            if formatted_seq and formatted_seq not in targets:
                targets.append(formatted_seq)

    return targets


def validate_dna(sequence):
    """Ensures that the sequence contains only valid canonical DNA characters."""
    return bool(re.match(r"^[ACGT]+$", sequence.upper()))


def check_cds_reading_frame(cds_seq):
    """Verifies biological reading-frame integrity of the CDS (ATG start, multiple of 3, stop codon)."""
    warnings = []
    if len(cds_seq) % 3 != 0:
        warnings.append(f"CDS length ({len(cds_seq)} bp) is not a multiple of 3 (frameshift risk).")
    if not cds_seq.startswith("ATG"):
        warnings.append("CDS does not start with canonical start codon 'ATG'.")
    if cds_seq[-3:] not in ("TAA", "TAG", "TGA"):
        warnings.append("CDS does not end with a canonical stop codon (TAA/TAG/TGA).")
    return warnings


def check_junction_safety(left_flank, cassette, right_flank, max_homopolymer=5):
    """
    Ligation-junction homopolymer audit:
    Checks the 5' (left_flank[-10:] + cassette[:10]) and 3' (cassette[-10:] + right_flank[:10])
    ligation junctions for accidental homopolymer runs (>= max_homopolymer).
    """
    alerts = []
    j5 = left_flank[-10:] + cassette[:10]
    j3 = cassette[-10:] + right_flank[:10]

    homopolymer_regex = re.compile(
        rf"(A{{{max_homopolymer},}}|C{{{max_homopolymer},}}|G{{{max_homopolymer},}}|T{{{max_homopolymer},}})"
    )

    for label, junc in (("5' junction", j5), ("3' junction", j3)):
        hp_match = homopolymer_regex.search(junc)
        if hp_match:
            alerts.append(f"{label} homopolymer ({hp_match.group(0)})")

    return alerts


# =============================================================================
# 2. INTERACTIVE 5-PART BIOBLOQU DEFINITION (DIRECT SUGGESTIONS IN PROMPT)
# =============================================================================

def prompt_dna_part(part_name, default_seq):
    """Prompts the user for a DNA part; pressing Enter accepts the suggested default."""
    while True:
        user_val = input(f" -> {part_name} [Enter for default: {default_seq}]: ").strip().upper()
        if not user_val:
            return default_seq
        if validate_dna(user_val):
            return user_val
        print(" [-] Invalid sequence. Use only canonical DNA bases (A, C, G, T).")


def define_biobloqu_components():
    """
    Displays each part of the 5-part BioBloQu cassette as a prompt suggestion.
    Press Enter to accept each default sequence or type a custom sequence.
    """
    default_promoter = "TAATACGACTCACTATA"
    default_rbs = "AAGGAG"
    default_spacer = "ATATACC"
    default_cds = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGTAA"
    default_terminator = "GGGTTTTTTG"

    print("\n=======================================================")
    print(" BioBloQu SEQUENCE CONFIGURATION (5-Part Cassette)")
    print(" Type a custom sequence OR press Enter to accept each suggestion:")
    print("=======================================================")

    promoter = prompt_dna_part("PROMOTER", default_promoter)
    rbs = prompt_dna_part("RBS", default_rbs)
    spacer = prompt_dna_part("SPACER", default_spacer)
    cds = prompt_dna_part("CDS", default_cds)
    terminator = prompt_dna_part("TERMINATOR", default_terminator)

    complete_biobloqu = promoter + rbs + spacer + cds + terminator

    print("\n[+] BioBloQu Block Successfully Assembled:")
    print(f"  * Promoter     : {promoter} ({len(promoter)} bp)")
    print(f"  * RBS          : {rbs} ({len(rbs)} bp)")
    print(f"  * Spacer       : {spacer} ({len(spacer)} bp)")
    print(f"  * CDS          : {cds} ({len(cds)} bp)")
    print(f"  * Terminator   : {terminator} ({len(terminator)} bp)")
    print(f"  * Total Length : {len(complete_biobloqu)} bp")

    frame_warnings = check_cds_reading_frame(cds)
    if frame_warnings:
        for w in frame_warnings:
            print(f"  [!] Biological Warning: {w}")
    else:
        print("  [OK] CDS Reading-Frame Check: Valid ORF (ATG start, multiple of 3, canonical stop codon).")

    return complete_biobloqu


# =============================================================================
# 3. QUANTUM BOUNDARY VALIDATOR (2-QUBIT ORTHOGONAL + TRUE MCP PHASE KICKBACK)
# =============================================================================

def dna_to_bitstring(seq):
    """Maps A->00, C->01, G->10, T->11."""
    return "".join(BASE_TO_BITS[b] for b in seq.upper())


def build_validator_circuit(genomic_chunk, target_chunk):
    """
    Constructs the 2-qubit-per-base orthogonal phase-kickback validator circuit:
    - Uses a genuine Multi-Controlled Phase gate MCP(pi) acting on val_reg in |+>.
    - Exact match    -> phase kickback flips |+> to |-> -> H maps to |1> (approved).
    - False positive -> MCP(pi) acts as identity on |+> -> H maps to |0> (rejected).
    """
    gen_bits = dna_to_bitstring(genomic_chunk)
    tgt_bits = dna_to_bitstring(target_chunk)
    n_data = len(gen_bits)

    data_reg = QuantumRegister(n_data, 'genome')
    val_reg = QuantumRegister(1, 'val')
    meas_reg = ClassicalRegister(1, 'meas')
    qc = QuantumCircuit(data_reg, val_reg, meas_reg)

    # 1. Load actual genomic window into data_reg (Z-basis orthogonal encoding)
    for i, bit in enumerate(gen_bits):
        if bit == '1':
            qc.x(data_reg[i])

    # 2. Put validation ancilla in superposition |+>
    qc.h(val_reg[0])

    # 3. Align target bits to |11...1>
    for i, bit in enumerate(tgt_bits):
        if bit == '0':
            qc.x(data_reg[i])

    # 4. Entangled non-Clifford MCZ phase-kickback gate via MCP(pi)
    qc.mcp(math.pi, list(data_reg), val_reg[0])

    # 5. Uncompute target alignment
    for i, bit in enumerate(tgt_bits):
        if bit == '0':
            qc.x(data_reg[i])

    # 6. Interference readout on validation ancilla: |-> -> |1>, |+> -> |0>
    qc.h(val_reg[0])
    qc.measure(val_reg[0], meas_reg[0])
    return qc


def build_nisq_noise_model(p1=0.001, p2=0.008, p_readout=0.015):
    """Constructs a realistic NISQ NoiseModel (1q/2q depolarizing + readout error)."""
    noise_model = NoiseModel()
    err_1q = depolarizing_error(p1, 1)
    err_2q = depolarizing_error(p2, 2)
    ro_err = ReadoutError([[1 - p_readout, p_readout], [p_readout, 1 - p_readout]])

    noise_model.add_all_qubit_quantum_error(err_1q, ['x', 'h', 'u', 'u1', 'u2', 'u3', 'rz', 'sx'])
    noise_model.add_all_qubit_quantum_error(err_2q, ['cx'])
    noise_model.add_all_qubit_readout_error(ro_err)
    return noise_model


def export_validator_artifacts(qc, txt_path="quram_assembly_validator_circuit.txt", qasm_path="quram_assembly_validator_circuit.qasm"):
    """Exports ASCII circuit diagram and OpenQASM code for Supplementary Material."""
    with open(txt_path, 'w', encoding='utf-8') as f:
        f.write(str(qc.draw(output='text', fold=120)))

    try:
        from qiskit import qasm2
        qasm_str = qasm2.dumps(qc)
    except Exception:
        try:
            qasm_str = qc.qasm()
        except Exception:
            qasm_str = "// OpenQASM export unavailable in this Qiskit version.\n"

    with open(qasm_path, 'w', encoding='utf-8') as f:
        f.write(qasm_str)

    print(f"[OK] Validator circuit artifacts exported: '{txt_path}' and '{qasm_path}'")


def run_nisq_validator_benchmark(sample_chunk, shots=2048):
    """
    Benchmarks the 9-qubit validator circuit under Ideal vs. Realistic NISQ NoiseModel
    for both a True Positive (exact match) and a False Positive (1-bp mutation).
    """
    chunk_4 = sample_chunk[:4] if len(sample_chunk) >= 4 else sample_chunk.ljust(4, 'A')
    mutated_base = 'C' if chunk_4[-1] != 'C' else 'G'
    false_pos_chunk = chunk_4[:-1] + mutated_base

    qc_tp = build_validator_circuit(chunk_4, chunk_4)
    qc_fp = build_validator_circuit(false_pos_chunk, chunk_4)
    export_validator_artifacts(qc_tp)

    ideal_sim = AerSimulator()
    nisq_sim = AerSimulator(noise_model=build_nisq_noise_model())

    tp_ideal = ideal_sim.run(transpile(qc_tp, ideal_sim, optimization_level=0), shots=shots).result().get_counts().get('1', 0) / shots
    fp_ideal = ideal_sim.run(transpile(qc_fp, ideal_sim, optimization_level=0), shots=shots).result().get_counts().get('1', 0) / shots

    t_tp_nisq = transpile(qc_tp, basis_gates=['cx', 'rz', 'sx', 'x', 'h'], optimization_level=1)
    t_fp_nisq = transpile(qc_fp, basis_gates=['cx', 'rz', 'sx', 'x', 'h'], optimization_level=1)
    tp_nisq = nisq_sim.run(t_tp_nisq, shots=shots).result().get_counts().get('1', 0) / shots
    fp_nisq = nisq_sim.run(t_fp_nisq, shots=shots).result().get_counts().get('1', 0) / shots

    print("\n--- QUANTUM VALIDATOR BENCHMARK (IDEAL vs. NISQ NoiseModel) ---")
    print(f"  * True Positive  ('{chunk_4}' == '{chunk_4}') -> Ideal: {tp_ideal*100:.2f}% | NISQ: {tp_nisq*100:.2f}%")
    print(f"  * False Positive ('{false_pos_chunk}' != '{chunk_4}') -> Ideal: {fp_ideal*100:.2f}% | NISQ: {fp_nisq*100:.2f}% (Rejected)")
    return tp_ideal, tp_nisq, fp_ideal, fp_nisq


def quantum_validate_chunk(genomic_chunk, target_chunk, simulator, circuit_cache, shots=1024):
    """Executes the cached transpiled 2-qubit phase-kickback validator on AerSimulator."""
    if len(genomic_chunk) != len(target_chunk) or not validate_dna(genomic_chunk):
        return 0.0

    cache_key = (genomic_chunk, target_chunk)
    t_qc = circuit_cache.get(cache_key)

    if t_qc is None:
        qc = build_validator_circuit(genomic_chunk, target_chunk)
        t_qc = transpile(qc, simulator, optimization_level=0)
        circuit_cache[cache_key] = t_qc

    counts = simulator.run(t_qc, shots=shots).result().get_counts()
    return counts.get('1', 0) / shots


def quantum_validate_site(genomic_window, target_seq, simulator, circuit_cache=None, chunk_size=4, shots=1024):
    """Validates all bases in fixed-size chunks (4 bp = 9 qubits) with O(k) memory."""
    if circuit_cache is None:
        circuit_cache = {}
    if len(genomic_window) != len(target_seq):
        return 0.0

    confidences = []
    for i in range(0, len(target_seq), chunk_size):
        g_chunk = genomic_window[i:i + chunk_size]
        t_chunk = target_seq[i:i + chunk_size]
        conf = quantum_validate_chunk(g_chunk, t_chunk, simulator, circuit_cache, shots=shots)
        confidences.append(conf)
        if conf <= 0.50:
            return conf

    return min(confidences) if confidences else 0.0


# =============================================================================
# 4. UNLIMITED STREAMING MULTI-TARGET REVERSE SPLICING ENGINE (3' -> 5')
# =============================================================================

def stream_in_silico_genome_assembly(genome_path, target_sequences, biobloqu, output_name="Final_Synthetic_Genome.fasta", block_size=16 * 1024 * 1024):
    """
    Streams a reference genome of ANY size directly from disk to disk,
    validates every site via the 9-qubit MCP(pi) phase-kickback quantum circuit,
    audits biological ligation junctions, and executes linear-time 3' -> 5' Reverse Insertion.
    """
    print("\n[+] Initiating Unlimited-Size Multi-Target Quantum Scanning & Reverse Splicing...")

    run_nisq_validator_benchmark(target_sequences[0], shots=2048)

    max_target_len = max(len(t) for t in target_sequences)
    overlap_len = max(0, max_target_len - 1)

    simulator = AerSimulator()
    circuit_cache = {}

    total_bp_read = 0
    total_bp_written = 0
    total_sites_analyzed = 0
    total_insertions_made = 0
    total_junction_alerts = 0

    boundary_tail = ""
    line_carry = ""
    global_offset = 0

    block_iter = fasta_block_streamer(genome_path, block_size=block_size)
    current_raw = next(block_iter, None)

    with open(output_name, 'w', encoding='utf-8') as out_f:
        out_f.write(">Synthetic_Genome_In_Silico_Qu\n")

        while current_raw is not None:
            next_raw = next(block_iter, None)
            is_last_block = (next_raw is None)

            total_bp_read += len(current_raw)
            block_seq = boundary_tail + current_raw
            block_len = len(block_seq)

            # Reserve 2 * overlap_len on non-final blocks so boundary-spanning targets
            # can expand flush_cut safely while still preserving >= overlap_len in boundary_tail.
            safe_limit = block_len if is_last_block else max(0, block_len - 2 * overlap_len)
            flush_cut_orig = block_len if is_last_block else safe_limit

            # 1. Locate all candidate occurrences within [0, flush_cut_orig), expanding
            # flush_cut_orig if a match crosses it so no overlapping boundary target is skipped.
            scanned_until = 0
            candidate_locations = []
            seen_candidates = set()

            while True:
                new_max_end = flush_cut_orig
                for target in target_sequences:
                    start = scanned_until
                    while start < flush_cut_orig:
                        idx = block_seq.find(target, start)
                        if idx == -1 or idx >= flush_cut_orig:
                            break
                        key = (idx, target)
                        if key not in seen_candidates:
                            seen_candidates.add(key)
                            candidate_locations.append(key)
                            if not is_last_block and (idx + len(target)) > new_max_end:
                                new_max_end = min(block_len, idx + len(target))
                        start = idx + 1

                scanned_until = flush_cut_orig
                if is_last_block or new_max_end <= flush_cut_orig:
                    break
                flush_cut_orig = new_max_end

            # 2. CRITICAL REVERSE ORDERING (3' -> 5') within the block
            candidate_locations.sort(key=lambda x: (x[0] + len(x[1]), x[0]), reverse=True)

            # 3. Quantum Validation & Junction Audit
            approved_insertions = []

            for local_idx, target in candidate_locations:
                total_sites_analyzed += 1
                genomic_window = block_seq[local_idx:local_idx + len(target)]
                probability = quantum_validate_site(
                    genomic_window, target, simulator, circuit_cache, chunk_size=4, shots=1024
                )

                if probability > 0.50:
                    ins_pt = local_idx + len(target)
                    approved_insertions.append(ins_pt)
                    total_insertions_made += 1

                    # Ligation-junction homopolymer check
                    left_flank = block_seq[max(0, ins_pt - 10):ins_pt]
                    right_flank = block_seq[ins_pt:min(block_len, ins_pt + 10)]
                    j_alerts = check_junction_safety(left_flank, biobloqu, right_flank)
                    if j_alerts:
                        total_junction_alerts += 1

                    if total_insertions_made <= 20:
                        alert_str = f" | [Junction Note: {', '.join(j_alerts)}]" if j_alerts else ""
                        print(f"[*] Site [{global_offset + local_idx:,}] | Quantum Confirmation: {probability * 100:.2f}% -> Spliced.{alert_str}")
                else:
                    print(f"[-] Site [{global_offset + local_idx:,}] REJECTED by quantum oracle (False positive: {probability * 100:.2f}%).")

            # Sort insertion points strictly descending (handles overlapping targets of varying lengths)
            approved_insertions.sort(reverse=True)

            # Assemble the flushed portion in 3' -> 5' reverse order in O(block_len) linear time
            if approved_insertions:
                rev_parts = []
                cursor_right = flush_cut_orig
                for ins_pt in approved_insertions:
                    rev_parts.append(block_seq[ins_pt:cursor_right])
                    rev_parts.append(biobloqu)
                    cursor_right = ins_pt
                rev_parts.append(block_seq[0:cursor_right])
                rev_parts.reverse()
                edited_flush = "".join(rev_parts)
            else:
                edited_flush = block_seq[:flush_cut_orig]

            # Stream edited block directly to disk in standard 80-char FASTA lines
            total_bp_written += len(edited_flush)
            combined_out = line_carry + edited_flush
            full_lines_end = (len(combined_out) // 80) * 80
            for i in range(0, full_lines_end, 80):
                out_f.write(combined_out[i:i + 80] + "\n")
            line_carry = combined_out[full_lines_end:]

            boundary_tail = block_seq[flush_cut_orig:]
            global_offset += flush_cut_orig
            current_raw = next_raw

        if line_carry:
            out_f.write(line_carry + "\n")

    print("\n=======================================================")
    print(" FINAL GENOMIC ASSEMBLY REPORT (UNLIMITED STREAMING)")
    print("=======================================================")
    print(f" Total Sites Analyzed            : {total_sites_analyzed:,}")
    print(f" Splicings successfully executed : {total_insertions_made:,}")
    print(f" Junction Homopolymer Notes      : {total_junction_alerts:,}")
    print(f" Cassette Inserted per Site      : {len(biobloqu)} bp")
    print(f" Original Genome Length          : {total_bp_read:,} bp")
    print(f" Final Synthetic Genome Length   : {total_bp_written:,} bp")
    print(f" Output FASTA Saved As           : '{output_name}'")
    print(" Circuit Artifacts Saved As      : 'quram_assembly_validator_circuit.txt' & '.qasm'")


# =============================================================================
# 5. MAIN FLOW (INTERACTIVE MENU)
# =============================================================================

def main():
    print("===============================================================")
    print("  QuRAM-assembly - HYBRID QRAM UNLIMITED GENOME ASSEMBLER      ")
    print("===============================================================")

    genome_path = input("\n[1] Enter the path to the Original Genome file (.fasta or .txt): ").strip()
    if not os.path.exists(genome_path):
        print(f"[-] Error: File '{genome_path}' not found. Operation aborted.")
        return

    print(f" -> Unlimited disk-streaming activated for '{genome_path}'.")

    print("\n[2] Obtain TARGET(s) found by QuRAM-search:")
    print("    [1] Extract automatically from the report file (.txt)")
    print("    [2] Enter manually in the terminal (comma separated)")
    target_option = input(" Choose an option: ").strip()

    target_sequences = []
    if target_option == '1':
        report_path = input(" -> Enter the path to the report (e.g., analysis_result.txt): ").strip()
        target_sequences = extract_targets_from_report(report_path)
    else:
        print(" -> Enter the TARGET sequence(s) separated by commas (e.g., AAAATCTGTCATAAATTATC, ATTATTCTCCTTTCTTTAGT):")
        manual_input = input(" -> ").strip()
        target_sequences = [c.strip().upper() for c in manual_input.split(',') if c.strip()]

    target_sequences = [c for c in target_sequences if validate_dna(c)]

    if not target_sequences:
        print("[-] No valid target sequences provided. Exiting program.")
        return

    print(f" -> {len(target_sequences)} target(s) loaded: {target_sequences}")

    biobloqu = define_biobloqu_components()

    output_name = input("\n[3] Output FASTA file name (Press Enter for 'Final_Synthetic_Genome.fasta'): ").strip()
    if not output_name:
        output_name = "Final_Synthetic_Genome.fasta"
    elif not output_name.endswith(".fasta"):
        output_name += ".fasta"

    stream_in_silico_genome_assembly(genome_path, target_sequences, biobloqu, output_name=output_name)


if __name__ == "__main__":
    main()