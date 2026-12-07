# A Barrier Atlas for Harborth's Conjecture: What Works, What Fails, and Why

**Author:** Thomas Schulze  
Self-contained research synthesis (`v1.1.0`), standalone LaTeX monograph ([`paper/paper_barrier_atlas.pdf`](paper/paper_barrier_atlas.pdf) / [`paper/paper_barrier_atlas.tex`](paper/paper_barrier_atlas.tex)), and pure-Python standard-library verification suite (`run_all_barrier_atlas.py`, 4 verifiers / 17 sections, zero floats, zero `/` division operators, zero `assert` statements, zero NumPy; typical runtime ~20–35 s on Python 3.12 depending on hardware).

> **Important Epistemic & AI-Provenance Notice:** Harborth's conjecture for general $l \ge 3$ remains **open**. All positive lower bounds, proved obstructions, verification scripts, and monographs in this series were developed with substantial assistance from automated AI mathematical reasoning systems. In the tables below, `[2-ref]` / `[1-ref]` indicate automated audits by two / one independent AI referee models, and `[unref]` indicates un-refereed computational or exploratory results. **Neither this monograph nor any companion repository has yet been refereed by a human mathematician.**

---

## 1. What Works (Positive Baseline Across Five Live Companion Repositories)

| Companion Repository | Version | Headline Verified Result | Technology |
|---|---|---|---|
| [`harborth-k33n`](https://github.com/schulzee/harborth-k33n) | `v1.1.1` | Unconditional classical $\mathrm{cr}(K_{3,3,n}) = H(3,3,n)$ for all $n \ge 1$ | Zero-SAT core peeling + Kleitman $K_{6,n}$ + Tutte |
| [`harborth-knnn-flag`](https://github.com/schulzee/harborth-knnn-flag) | `v3.1.0` | General topological $\liminf \mathrm{cr}(K_{n,n,n})/H(n,n,n)$: **`> 0.956282`** (pure), **`> 0.958889`** (Balogh et al.), **`> 0.966121`** ($+G_1$ Zar.); $\gamma_8^{\mathrm{v2}}(0) > 0.958092$; exact stability refutations (Thms. 1.6–1.8) | $m=7$ tripartite ($164{,}909$ flags) & $m=8$ bipartite ($357{,}491$ flags) exact integer SOS |
| [`harborth-k444-k446`](https://github.com/schulzee/harborth-k444-k446) | `v1.0.0` | Unconditional classical $\mathrm{cr}(K_{4,4,4})=60$, $\mathrm{cr}(K_{4,4,5})=92$, $\mathrm{cr}(K_{4,4,6})=124$ | $9{,}098$ `lrat-check` proofs ($56.24\text{ GiB}$), $3{,}240$ dual LPs, Reduction Lemma `F1–F11` |
| [`harborth-conjd`](https://github.com/schulzee/harborth-conjd) | `v4.0.0` | All-$N \ge 5$ $e_2 \le 2$, all $e_2 \le 4$ through $N = 21$, and full $N \le 15$ & $N = 17$ unbalanced polynomial detectors (Conjecture D) + Lean 4 algebraic core | Exact rational / $\mathbb{F}_2$ Laurent coalescing + Lean 4.33.1 |
| [`harborth-knnn-pure`](https://github.com/schulzee/harborth-knnn-pure) | `v2.0.0` | Zero-computer pure-math bounds (mod. Schaefer--Štefankovič, 2026): unrestricted $\liminf \mathrm{iocr}/A \ge 389/500 = \mathbf{0.778000}$ ($> 7/9$); good drawings $\liminf \mathrm{cr}/A \ge 427{,}001/540{,}000 > \mathbf{0.7907425}$ | Elementary zero-computer parity, Fubini, and block-superadditivity proofs |
| *Workspace zero-flag follow-ups* | *(un-packaged)* | Modulo ordinary bipartite Zarankiewicz: **`> 0.860269`** balanced and **`>= 0.860268`** uniform (`[2-ref]`). Modulo **bipartite $\mathrm{iocr}$ Zarankiewicz** ($\gamma_{\mathrm{iocr}}=1$): **`> 0.876198`** ordinary $\mathrm{cr}$ and **`> 0.863080`** unrestricted $\mathrm{iocr}$ (`[1-ref]`) | Elementary $m=6$ rotation algebra + bipartite Zarankiewicz / $\mathrm{iocr}$ parity cancellation |

**Literature context:** Ho (2004) showed Zarankiewicz for $K_{7,n}$ ($n \le 20$) implies $\mathrm{cr}(K_{3,3,n}) = H(3,3,n)$ (our `harborth-k33n` proof is independent and unconditional classical, using only Kleitman's 1970 $K_{6,n}$); Ho (2008) proved Zarankiewicz implies $\mathrm{cr}(K_{1,m,n}) = H(1,m,n)$ whenever at least one of $m,n$ is even, and Yang–Wang (2021) completed the odd–odd case (together covering all $m,n$); Yang et al. (2022) proved the analogous reduction for $K_{1,1,m,n}$ with $m,n$ even. Late-2026 preprints (OpenAI, Balko, Salazar, Schaefer–Štefankovič) claim complete proofs of Zarankiewicz and Harary–Hill; pending conventional peer review, all Zarankiewicz-dependent bounds here remain explicitly labeled as conditional.

**Key structural takeaway:** Even assuming **100% full global $K_{n,2n}$ Zarankiewicz** ($\gamma = 1$) only lifts our $m = 7$ balanced topological bound from `0.958889` to `0.966121`. Bipartite Zarankiewicz is **not** the primary active bottleneck in our current bounds; the remaining `3.388%` gap (and the finite walls at $K_{4,4,7}$ and $K_{4,5,5}$, where Zarankiewicz is already classically proved) is a genuinely **tripartite** coupling obstruction.

---

## 2. What Fails and Why (Six Audited Barrier Categories)

| Category | Proved Barrier / Tested Dead End | Audit Level | Verification Scope |
|---|---|---|---|
| **I. Stability & Non-Uniqueness** | 2-sided cylinder caps scalar two-inequality proofs at `17/18`; $\mathrm{Tet}(4)+\mathrm{Oct}(6)$ refutes linear $R \ge 1 + c V_{\mathrm{avg}}$; Thm. 1.7 ($K_{24k,24k}$) refutes positive-penalty two-sided $f(V_X,V_Y)$ at $L=(1/144, 25/2304)$; Thm. 1.8 ($K_{12k,12k,12k}$) refutes 3-cut coherence rigidity ($V_{\mathrm{avg}} \to 1/72 > 0$ at $R_A=R_B=R_C=1, \mathrm{cr}=H$). | `PROVED` (`[1-ref]`) | Bundled (`verify_tet4_oct6_exact_stability_barrier.py`, `verify_twosided_and_threecut_refutations.py`, `verify_classic_and_finite_barriers.py` Sec. 1) + all-$k$ Lemma 6.1 in `harborth-knnn-flag v3.1.0` |
| **II. Flag Algebras ($m=7, 8$)** | $m=8$ 3-color / $m=9$ 2-color SDP infeasible at workstation scale; on the numerical $m=7$ $+G_1$ primal (`0.965916`), `212/213` audited $\mathrm{cr}\le 5$ flags are realizable (`99.98%` of audited mass) and `0/28` tested degree-$\le 7$ conditioned Zarankiewicz ($R_3/R_2/R_1/G_0$) cuts are violated. | `COMPUTED` (`[unref]`) | Sec. 3 of monograph (bounded diagnostic; external primal SDP) |
| **III. Edge-Chain Polynomials (Single-Grid & Coupled 3-Axis)** | Single-grid $(m+l)\times(n+l)$ space capped at $H - z(l)\lfloor mn/2\rfloor + O_l(m+n)$ for fixed $l \ge 4$; coupled 3-axis multi-grid $S_{\mathrm{3axis}}(2r,2r,2r)$ obeys low-mixed rank ceiling $\frac{3+m}{9}A + O(r^3)$ ($\frac{1}{3}A + O(r^3)$ at $m=0$); abstract $\mathcal{I}_{\mathrm{strong}}(K_{3,3,3})$ has identical exact dimensions (`163/432` [rk `269`], `pure_bip=3/108` [rk `105`], `pure_mix=72/324` [rk `252`]) over both $\mathbb{F}_2$ and $\mathbb{Q}$; straight-line witnesses `Nested_6ray` ($b-3=0, \bar\rho=1/3$) and $H(2r; d)$ obstruct rotation-aware interleaving trade-offs. | `PROVED` (`[1-ref]`/`[unref]`) | Bundled (`verify_ss_tripartite_obstructions.py` Secs. 1–4) + external Thm. 2.3 & workspace proofs |
| **IV. Surgery, Rerouting & Peeling** | Optimal rectilinear $K_{3,3,3..3,4,4}$ with no optimal $K_{2,m,n}$ deletion; $\mathcal{F}_4$-exclusion refuted (`23.24%` $\mathcal{F}_4$, `0.82737` pairwise ceiling); summed 2-edge rerouting has `65.9%–75.0%` average slack on octahedral Harborth $K_{4,4,4..8,8,8}$; Split-Disk refutes linear single-cut peeling $M_A + c E_A \ge L_{0,A}$ for every $c > 0$; decoupled 3-cut copositivity permits `23/24`; Woodall $D_6 - 3J$ non-copositive (`416/139 < 3`); clean-pair, even-cycle, $c^*=4$, and $\sqrt{2}$ walls. | `PROVED` (`[1-ref]`/`[2-ref]`/`[unref]`) | Bundled Secs. 1 & 6 (`23/24` phantom, Split-Disk formula checks, rerouting slack) + external workspace proofs |
| **V. Finite Subset-LP & Deletion Beyond $K_{4,4,6}$** | $K_{4,4,7}$ flat fractional phantom (`166 < 168`, `120/120` cuts); $K_{4,5,5}$ 6-sector LP (`89`/`99` rows) sits at `644/5 = 128.8` with **`404` canonical $B \leftrightarrow C$ even-parity phantoms** at `129`; exact 21-type matching-resolved 1/2-vertex deletion + bipartite + 2/3-part coarsening induction LP (taking Harborth/Zarankiewicz RHS as assumed inputs) closes all-even sizes but stays strictly below $H$ on every tested odd size (`89<92`, `7080/43<168`, `644/5<136`, `2040/11<192`, `153/2<82`). | `PROVED` (`[unref]`) | Bundled (`verify_classic_and_finite_barriers.py` Secs. 2, 3, 7) |
| **VI. $k$-Edges & 2-Page Witnesses** | Missing monochromatic diagonals in $K_{2,2}$ kill any linear identity in the 19-feature quadratic edge-color $k$-edge basis on $K_{2,2,3}$ and $K_{3,3,3}$; restricted positive-pole shellability search on $D_{\mathrm{oct}}(4,4,4)$ gives $s \le 3$. **Positive:** 8 explicit finite 2-page drawings attain exact $H(l,m,n)$ (`6` blocks on $K_{2,2,2..3,3,3}$, `8` blocks on $K_{4,4,4}, K_{6,6,6}, K_{8,8,8}=1{,}584$, `10` blocks on $K_{4,4,5}=92$). | `PROVED` (`[unref]`) | Bundled (`verify_classic_and_finite_barriers.py` Secs. 4–5; shellability external) |

---

## 3. Reproducing the Entire Bundled Verification Suite (~20–35 s on Python 3.12)

Requirements: **Python 3.10+ only** (100% CPython standard library; zero NumPy, zero external dependencies, zero float literals, zero `/` division operators, zero `assert` statements).

```bash
python3 -B -O run_all_barrier_atlas.py
```

The runner enforces:
1. **Exact-inventory `SHA256SUMS` verification** (rejects missing files, extra unhashed files, duplicate entries, or hash mismatches across every release file);
2. **AST hygiene audit** (`floats = 0`, `'/' = 0`, `assert = 0`) across all four verifiers;
3. **Live execution under `python3 -B -O -W error`** with explicit completion-marker checks and empty-`stderr` enforcement across all four verifiers (17 sections total):
   - [`verifiers/verify_tet4_oct6_exact_stability_barrier.py`](verifiers/verify_tet4_oct6_exact_stability_barrier.py) — One-sided $\mathrm{Tet}(4)+\text{weighted }\mathrm{Oct}(6)$ exact stability refutation (4 sections);
   - [`verifiers/verify_twosided_and_threecut_refutations.py`](verifiers/verify_twosided_and_threecut_refutations.py) — Two-sided bipartite ($K_{24k,24k}$) & tripartite three-cut rigidity ($K_{12k,12k,12k}$) refutations (2 sections, `72` `require` calls, `32,400 + 34,416` Case-1 checks, `0` triple crossings);
   - [`verifiers/verify_ss_tripartite_obstructions.py`](verifiers/verify_ss_tripartite_obstructions.py) — Coupled 3-axis $S_{\mathrm{3axis}}$ equivalence-class counts, abstract $\mathbb{F}_2$ and exact rational $\mathbb{Q}$ $\mathcal{I}_{\mathrm{strong}}(K_{3,3,3})$ (`163/432`, `pure_bip = 3/108`, `pure_mix = 72/324`), and `Nested_6ray` / Unbalanced 6-Ray $\bar\rho$ witnesses (4 sections);
   - [`verifiers/verify_classic_and_finite_barriers.py`](verifiers/verify_classic_and_finite_barriers.py) — Jittered finite two-sided cylindrical good drawings (`n=6,8,12,16`, `0` triple crossings), Split-Disk deficit formula evaluation & `23/24` phantom, $K_{4,4,7}$ phantom (`120/120`), $K_{4,5,5}$ exact LP (`89`/`99` rows, `644/5`) + `404` canonical even-parity phantoms at `129`, 19-feature quadratic $k$-edge non-existence, 8 exact finite 2-page Harborth witnesses through $K_{8,8,8}=1{,}584$, exact 2-edge rerouting slack on octahedral Harborth $K_{4,4,4..8,8,8}$, and exact 1/2-vertex deletion + 2/3-part coarsening LP barriers (7 sections).

---

## 4. Open Directions Beyond the Audited Walls

1. **Global or nonlinear tripartite coupling targeting $S_{R1}$:** A key structural signature separating the numerical $m=7$ $+G_1$ primal (`0.9659`) from Theorem 1.8's $H$-attaining $D_k^{\mathrm{tri}}$ is large tripartite anti-correlation $S_{R1} = +0.0852$ paired with $(F, D_{\mathrm{mix}}) = (+0.307, -0.614)$.
2. **Scale-free $K_{4,4,7}$ / $K_{4,5,5}$ coupling lemma:** Conceptual exclusion of simultaneous flat pair crossings and uniform positive apex deficits without exponential SAT case splits.
3. **2-page Harborth ($\nu_2(K_{n,n,n}) = H(n,n,n)$) via circle-graph Max-Cut:** Motivated by our 8 exact finite 2-page witnesses through $K_{8,8,8} = 1{,}584$.
4. **Lean 4 formalization of the finite Drawing-to-CNF Reduction Lemma (`F1–F11`):** Upgrading our $9{,}098$-LRAT proofs of $\mathrm{cr}(K_{4,4,4..6}) = 60, 92, 124$ to end-to-end machine-verified theorems.
