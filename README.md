# QuRAMAssembly: Quantum-Assisted Multi-Target In Silico Genome Assembler

**QuAssembly** is an *in silico* genome assembly and engineering tool that integrates quantum computing logic (via Qiskit) with bioinformatics pipelines. The software automates the scanning of genomic scars, validates each insertion site through quantum oracles, and executes the splicing of modular biological cassettes.

---

## 🧬 Key Features

* **Modular Assembly:** Custom or standardized configuration of gene expression blocks comprising:
  * Promoter
  * Ribosome Binding Site (RBS)
  * Enzyme / Coding Sequence
  * Terminator
* **Dynamic Scar Input:** Automated extraction of target sequences from analytical reports (e.g., SCARR) or manual terminal input.
* **Multi-Target Mapping:** Exhaustive scanning of repetitions and candidate loci across the host genome.
* **Reverse Splicing Strategy:** Descending-order sorting of cut sites to insert constructs without altering the coordinates and indices of upstream targets.
* **Quantum Splicing Validation:** Phase quantum circuit simulation with orthogonal encoding executed on the `AerSimulator` backend, ensuring high target specificity prior to sequence modification.
* **Standardized Export:** Output of the synthetic genome formatted according to traditional FASTA conventions (80 characters per line).

---

## 📦 Requirements and Dependencies

* **Python 3.8+**
* [Qiskit](https://qiskit.org/)
* [Qiskit Aer](https://github.com/Qiskit/qiskit-aer)
* [NumPy](https://numpy.org/)
* [Matplotlib](https://matplotlib.org/)

---

## 💻 Installation

1. Clone this repository:
```bash
git clone [https://github.com/YOUR_USERNAME/QuAssembly.git](https://github.com/YOUR_USERNAME/QuAssembly.git)
cd QuAssembly
