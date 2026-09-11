# QuRAMAssembly: Quantum-Assisted Multi-Target In Silico Genome Assembler

**QuAssembly** is an *in silico* genome assembly and engineering tool that integrates quantum computing logic (via Qiskit) with bioinformatics pipelines[cite: 2]. The software automates the scanning of genomic scars, validates each insertion site through quantum oracles, and executes the splicing of modular biological cassettes[cite: 2].

---

## 🧬 Key Features

* **Modular Assembly:** Custom or standardized configuration of gene expression blocks comprising[cite: 1, 2]:
  * Promoter[cite: 1, 2]
  * Ribosome Binding Site (RBS)[cite: 1, 2]
  * Enzyme / Coding Sequence[cite: 1, 2]
  * Terminator[cite: 1, 2]
* **Dynamic Scar Input:** Automated extraction of target sequences from analytical reports (e.g., SCARR) or manual terminal input[cite: 1, 2].
* **Multi-Target Mapping:** Exhaustive scanning of repetitions and candidate loci across the host genome[cite: 1, 2].
* **Reverse Splicing Strategy:** Descending-order sorting of cut sites to insert constructs without altering the coordinates and indices of upstream targets[cite: 1, 2].
* **Quantum Splicing Validation:** Phase quantum circuit simulation with orthogonal encoding executed on the `AerSimulator` backend, ensuring high target specificity prior to sequence modification[cite: 1, 2].
* **Standardized Export:** Output of the synthetic genome formatted according to traditional FASTA conventions (80 characters per line)[cite: 1, 2].

---

## 📦 Requirements and Dependencies

* **Python 3.8+**
* [Qiskit](https://qiskit.org/)[cite: 4]
* [Qiskit Aer](https://github.com/Qiskit/qiskit-aer)[cite: 2]
* [NumPy](https://numpy.org/)[cite: 2, 4]
* [Matplotlib](https://matplotlib.org/)[cite: 2]

---

## 💻 Installation

1. Clone this repository:
```bash
git clone [https://github.com/YOUR_USERNAME/QuAssembly.git](https://github.com/YOUR_USERNAME/QuAssembly.git)
cd QuAssembly
