# Structure and Band Gap of Silicon with Quantum ESPRESSO

Density functional theory (PBE) calculation of the lattice constant, density of states and band structure of silicon, from convergence tests to the final plots.

Hamdan Ashfaq · PhD student, Computational Science, San Diego State University and UC Irvine

![Band structure](figures/si_bands.png)

The full write-up is in [`report/silicon_report.pdf`](report/silicon_report.pdf).

## Results

| | This work (PBE) | Experiment |
|---|---:|---:|
| Lattice constant (Å) | 5.469 | 5.431 |
| Si-Si distance (Å) | 2.368 | 2.352 |
| Indirect gap (eV) | 0.611 | 1.17 |
| Direct gap at Γ (eV) | 2.55 | 3.38 |

* The valence band maximum is at Γ and the conduction band minimum is 85% of the way from Γ to X, so the gap is indirect.
* The lattice constant is 0.70% larger than experiment, which is typical for PBE.
* The gap is about half the measured one. This is the known PBE band gap problem, not a convergence error.

## Method

1. **Convergence.** Cutoffs of 24, 30 and 36 Ry and k-point grids of 6³, 8³ and 10³, with a target of 2 meV per atom.
2. **Relaxation.** Variable-cell relaxation of the two-atom primitive cell, starting from 10.26 bohr. The final pressure is 0.08 kbar.
3. **SCF** at the relaxed lattice constant of 10.3348 bohr.
4. **Density of states** on a 16³ grid with the tetrahedron method.
5. **Bands** along Γ-X-U|K-Γ-L-W-X. The path comes from SeeK-path, converted to the primitive vectors that Quantum ESPRESSO uses for `ibrav = 2`.

| Setting | Value |
|---|---|
| Pseudopotential | `Si.pbe-n-rrkjus_psl.1.0.0.UPF` (ultrasoft) |
| Cutoffs | 30 Ry (wavefunctions), 240 Ry (density) |
| k-points | 10³ (relaxation, SCF), 16³ (DOS) |

### Convergence

![Convergence tests](figures/si_convergence.png)

Going from 30 to 36 Ry changes the energy by 0.60 meV per atom. Going from an 8³ to a 10³ grid changes it by 1.59 meV per atom.

### Density of states

![Density of states](figures/si_dos.png)

The DOS is zero up to 0.625 eV, slightly more than the 0.611 eV gap from the bands, because no point of the 16³ grid falls on the conduction band minimum.

## Limitations

* PBE underestimates band gaps. A hybrid functional such as HSE should be closer to experiment.
* No spin-orbit coupling or atomic vibrations.
* The band minimum is taken from high-symmetry lines. The 16³ grid shows no states inside the gap, but it does not prove that the minimum lies on the line.

## Usage

Make the figures and print the key numbers from the saved outputs:

```bash
pip install -r requirements.txt
python scripts/plot_silicon.py
```

Rerun all calculations (needs Quantum ESPRESSO, and the pseudopotential from [`pseudo/README.md`](pseudo/README.md)):

```bash
bash scripts/run_all.sh 4      # number of MPI processes
```

The results here are from Quantum ESPRESSO 7.6.

## Repository layout

```
├── inputs/     Quantum ESPRESSO input files
├── outputs/    output files, DOS and band data
├── figures/    plots
├── scripts/    plotting script and a script that reruns everything
├── report/     report (PDF and LaTeX source)
└── pseudo/     where to get the pseudopotential
```

## References

* P. Giannozzi et al., J. Phys.: Condens. Matter 29, 465901 (2017). Quantum ESPRESSO.
* J. P. Perdew, K. Burke and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996). PBE.
* A. Dal Corso, Comput. Mater. Sci. 95, 337 (2014). PSlibrary.
* G. Prandini et al., npj Comput. Mater. 4, 72 (2018). SSSP.
* Y. Hinuma et al., Comput. Mater. Sci. 128, 140 (2017). SeeK-path, also the source of `figures/seekpath_bz.png`.

Experimental values are cited in the report.

## Acknowledgments

This was a mini-project for Prof. Mehmet Dogan at San Diego State University.

## License

MIT.
