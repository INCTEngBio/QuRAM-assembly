# 🧬 QuRAM-assembly: Hybrid QRAM Multi-Target In Silico Genome Assembler

[![Python 3.8+](https://img.shields.io/badge/Python-3.8%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Qiskit](https://img.shields.io/badge/Qiskit-Quantum%20SDK-6929C4?logo=qiskit&logoColor=white)](https://qiskit.org/)
[![Qiskit Aer](https://img.shields.io/badge/Validator-9--Qubit%20MCP%28%CF%80%29-0F766E)](https://github.com/Qiskit/qiskit-aer)
[![Memory](https://img.shields.io/badge/Streaming-Disk--to--Disk%20O%281%29-0284C7)](#architecture)
[![Ecosystem](https://img.shields.io/badge/Ecosystem-QuRAM%20Genomics-4F46E5)](#related-repositories)

**QuRAM-assembly** is a standalone, disk-to-disk multi-target *in silico* genome assembler operating under the **hybrid QRAM (classical master–quantum slave)** paradigm. It ingests target coordinates directly from **QuRAM-search** reports (or manual input), performs automated reading-frame and ligation-junction homopolymer audits on modular 5-part synthetic DNA cassettes (`BioBloQu`), authenticates every genomic cut site with a shallow **9-qubit non-Clifford $\text{MCP}(\pi)$ phase-kickback validator**, and executes linear-time **$3' \to 5'$ reverse splicing** in constant classical memory without shifting upstream coordinates.

---

## 🏗️ Architecture

```mermaid
flowchart LR
    A[Reference Genome FASTA<br/>+ Targets / analysis_result.txt] -->|16-MB Blocks<br/>2&#40;Lmax-1&#41; Buffer| B[Classical Master<br/>Boundary-Safe Candidate Scan]
    B -->|4-bp Chunks| C[9-Qubit Quantum Slave<br/>8 Data + 1 Ancilla MCP&#40;pi&#41;]
    C -->|Confidence > 50%| D[Bio-Safety Audits<br/>CDS ORF + 5'/3' Homopolymer]
    D -->|Descending Order| E[3' -> 5' Reverse Splicing<br/>Linear-Time O&#40;block_len&#41;]
    E --> F[Final_Synthetic_Genome.fasta<br/>+ Validator .txt & .qasm]
```

---

## ✨ Key Features

* **Unlimited Disk-to-Disk Streaming ($O(1)$ RAM):** Processes arbitrarily large FASTA/TXT genomes in **16-MB blocks** with a $2(L_{\max} - 1)$ boundary overlap buffer and dynamic flush-cutoff expansion so boundary-spanning or overlapping targets are never truncated.
* **9-Qubit Non-Clifford $\text{MCP}(\pi)$ Phase-Kickback Validator:** Partitions each candidate locus into 4-bp windows (8 data qubits + 1 validation ancilla = 9 qubits) using strictly orthogonal 2-qubit-per-base encoding (`A → |00⟩`, `C → |01⟩`, `G → |10⟩`, `T → |11⟩`). Exact matches induce phase kickback ($\vert{}+\rangle \to \vert{}-\rangle \to \vert{}1\rangle$, 100% ideal), while single-base mismatches yield $\vert{}0\rangle$ (0% ideal), triggering immediate rejection at $\le 50.0\%$ confidence. Includes transpiled circuit caching (`circuit_cache`) at `1,024` shots/chunk.
* **Strict Canonical DNA Sanitization:** Filters input targets via `^[ACGT]+$` and assigns `0.0` validation confidence to any genomic window containing ambiguous bases (`N`).
* **Modular 5-Part Synthetic Cassette (`BioBloQu`):** Interactive configuration of a standardized 100-bp computational benchmark construct (with one-key Enter defaults or custom user sequences):
  * **Promoter** (`TAATACGACTCACTATA`, 17 bp)
  * **RBS** (`AAGGAG`, 6 bp)
  * **Spacer** (`ATATACC`, 7 bp)
  * **CDS** (60-bp partial *egfp* + `TAA` stop codon)
  * **Terminator** (`GGGTTTTTTG`, 10 bp)
* **Automated Bio-Safety Sequence Audits:**
  * `check_cds_reading_frame`: Verifies `ATG` start codon, length divisible by 3, and canonical stop codon (`TAA`/`TAG`/`TGA`).
  * `check_junction_safety`: Inspects 20-bp windows centered on both $5'$ and $3'$ ligation junctions ($\pm 10$ bp) to flag accidental homopolymer runs ($\ge 5$ nt).
* **Linear-Time $3' \to 5'$ Reverse Insertion:** Sorts validated cut sites in strictly descending coordinate order within each block, guaranteeing that downstream insertions never shift upstream positional indices.
* **Built-In Ideal vs. NISQ Validator Benchmark:** Evaluates a True Positive (exact 4-bp prefix) against a False Positive (1-bp mutated control) over `2,048` shots under both ideal simulation and a realistic NISQ `NoiseModel` ($p_1 = 0.001$, $p_2 = 0.008$, $p_{\text{ro}} = 0.015$), exporting ASCII and OpenQASM 2.0 circuit artifacts.

---

## 📦 Requirements & Dependencies

| Dependency | Minimum Version / Role |
| :--- | :--- |
| **Python** | `3.8+` (UTF-8 runtime) |
| **Qiskit** | 9-qubit `MCP(π)` circuit synthesis, transpilation, and OpenQASM 2.0 export |
| **Qiskit Aer** (`qiskit-aer`) | `AerSimulator` backend and NISQ depolarizing/readout `NoiseModel` |

*(No external plotting or numerical array libraries are required for `QuRAM_assembly.py`.)*

---

## 💻 Installation

> **Auto-Bootstrap Note:** `QuRAM_assembly.py` includes an automatic local `venv` bootstrapper with Linux PEP-668 fallback. Manual virtual environment setup is still recommended for clean reproducibility.

### 1. Clone the Repository (All Platforms)
```bash
git clone [https://github.com/INCTEngBio/QuRAM-assembly.git](https://github.com/INCTEngBio/QuRAM-assembly.git)
cd QuRAM-assembly
```

### 2. Environment Setup & Dependency Installation

#### 🐧 Ubuntu / Debian Linux
```bash
# Install system prerequisites (Ubuntu 22.04+/24.04+)
sudo apt update
sudo apt install -y python3 python3-pip python3-venv

# Create and activate virtual environment
python3 -m venv venv
source venv/bin/activate

# Install dependencies
pip install --upgrade pip
pip install qiskit qiskit-aer
```

#### 🐧 Other Linux Distributions (Fedora / Arch)
```bash
python3 -m venv venv
source venv/bin/activate
pip install --upgrade pip
pip install qiskit qiskit-aer
```

#### 🪟 Windows (PowerShell)
```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1

# If script execution is blocked by PowerShell policy, run once:
# Set-ExecutionPolicy -Scope CurrentUser RemoteSigned

python -m pip install --upgrade pip
pip install qiskit qiskit-aer
```

#### 🪟 Windows (Command Prompt / CMD)
```cmd
python -m venv venv
venv\Scripts\activate.bat
python -m pip install --upgrade pip
pip install qiskit qiskit-aer
```

---

## 🚀 Step-by-Step Execution Guide

Launch the interactive assembler:

```bash
# Linux / Ubuntu
python3 QuRAM_assembly.py

# Windows
python QuRAM_assembly.py
```

### Step 1 — Provide the Reference Genome
```text
[1] Enter the path to the Original Genome file (.fasta or .txt): JCVI-syn3.0.fasta
```

### Step 2 — Load Target Sequences
Choose how to supply target sequences:
* **`[1]` Extract automatically from a QuRAM-search report:** Enter the path to `analysis_result.txt`.
* **`[2]` Enter manually:** Type comma-separated canonical DNA sequences (e.g., `AAAATCTGTCATAAATTATC, ATTATTCTCCTTTCTTTAGT`).

### Step 3 — Configure the 5-Part `BioBloQu` Cassette
For each genetic element (`PROMOTER`, `RBS`, `SPACER`, `CDS`, `TERMINATOR`), either type a custom canonical DNA sequence (`A, C, G, T`) or press **Enter** to accept the 100-bp computational benchmark default. The script immediately displays the assembled cassette length and ORF verification status.

### Step 4 — Choose the Output FASTA Filename
```text
[3] Output FASTA file name (Press Enter for 'Final_Synthetic_Genome.fasta'):
```
Press **Enter** to save as `Final_Synthetic_Genome.fasta` or provide a custom filename.

---

## 📂 Output Files & Console Report

| Output Artifact | Description |
| :--- | :--- |
| `Final_Synthetic_Genome.fasta` *(or custom name)* | Edited genome streamed directly to disk in standard **80-character-per-line FASTA** format under header `>Synthetic_Genome_In_Silico_Qu`. |
| `quram_assembly_validator_circuit.txt` | ASCII diagram of the 9-qubit True Positive $\text{MCP}(\pi)$ phase-kickback validator circuit. |
| `quram_assembly_validator_circuit.qasm` | OpenQASM 2.0 representation of the 9-qubit validator circuit. |
| **Terminal Summary Report** | Displays Ideal vs. NISQ TP/FP discrimination margins, per-site quantum confirmation probabilities (first 20 sites), $5'/3'$ homopolymer junction notes, total splicings executed, and original vs. final genome lengths. |

---

## 🔗 Related Repositories

* **Upstream Stage (Target Search):** [QuRAM-search](https://github.com/INCTEngBio/QuRAM-search) — Disk-streamed genomic pre-screening and 12-qubit Indexed Grover QROM search.
* **Foundational Purely Quantum Primitives:** [Qu-search](https://github.com/INCTEngBio/Qu-search) & [Qu-assembly](https://github.com/INCTEngBio/Qu-assembly).

---

## 👥 Authors

* **Deborah Bambil**
* **Patrícia Verdugo Pascoal**
* **Elíbio Leopoldo Rech Filho**
* **Rayane Nunes Lima**
* **Marco Antônio de Oliveira**
* **Luisa Mayumi Arake de Tacca**
