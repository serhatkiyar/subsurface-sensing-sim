# Subsurface Detectability and Multi-Sensor Discriminability of Buried Archaeological Wooden Structures in Karstic Terrains

*Full English deep-research literature review archive supporting Group 4's Week 1 inventory (`docs/kaynak_envanteri.md`) and initial petrophysical prior bounds (`params/material_priors.yaml`).*

---

## Executive Summary

Subsurface detection and discrimination of buried, variably degraded archaeological wooden structures—such as historic timber assemblies or boat-like hull remains—embedded within heterogeneous, karstic limestone and sediment-filled landscapes constitute an ill-posed inverse problem governed by severe petrophysical overlap, conductive electromagnetic attenuation, and structural equifinality. Across the physical regimes interrogated by ground-penetrating radar (GPR, 50–500 MHz), direct-current electrical resistivity tomography (ERT), and multi-coil frequency-domain electromagnetic induction (EMI), archaeological wood occupies no fixed physical signature. Instead, its constitutive parameters—relative dielectric permittivity ($\varepsilon_r$), electrical conductivity ($\sigma$), electrical resistivity ($\rho$), and dimensionless volume magnetic susceptibility ($\kappa$)—shift across more than 12 orders of magnitude in resistivity (and up to 18 orders when high-temperature charring is included) and over an order of magnitude in permittivity depending on moisture saturation, orthotropic grain orientation, fungal biodeterioration, cation enrichment, diagenetic mineralization, pyrolysis temperature, and waterproofing bitumen or pitch coatings. Embedded within karstified carbonate bedrock, air- or clay-filled dissolution cavities, gravelly colluvium, and buried stone masonry, multiple plausible preservation states fall into physical blind spots where no individual sensor can separate an archaeological timber hypothesis (H1) from natural geological confounders (H0) or alternative anthropogenic constructions (H2).

Quantifying these detectability boundaries in a computational geophysics and statistical modeling framework requires three tightly coupled methodological components:
1. **Physics-based forward simulations:** Moving beyond homogeneous, lossless point-value abstractions to 3D/2D FDTD GPR solvers incorporating Debye soil dispersion, heterogeneity, and realistic antenna models (`gprMax`), unstructured-mesh or finite-volume DC resistivity solvers (`pyGIMLi`, `SimPEG`), and full nonlinear Maxwell EMI operators capturing coil-height bias and high-induction-number breakdown over conductive clays (`SimPEG`, `EMagPy`).
2. **Global sensitivity analysis (GSA):** Pairing Latin Hypercube Sampling (LHS) with Morris elementary-effects screening and Sobol variance decomposition (`SALib` or surrogate metamodels such as Polynomial Chaos Expansion) to isolate dominant detectability drivers and parameter interactions without exhausting computational budgets.
3. **Dependent multi-sensor Bayesian inference and false-alarm control:** Explicitly avoiding conditional-independence assumptions across GPR, ERT, and EMI because shared hydrological and lithological confounders (volumetric soil moisture and clay content) induce strong inter-sensor correlation that causes Naive Bayes rules to double-count evidence. Under the extreme class imbalance of wide-area surveys, validation requires spatially independent calibration/validation splits, PR-AUC alongside ROC-AUC, and explicit FPR, FDR, and PPV control.

---

## 1. Physical Property Parameter Ranges ($\Pi = \{\varepsilon_r, \sigma, \rho, \kappa\}$)

At GPR frequencies (50–500 MHz), electromagnetic wave velocity depends primarily on the real part of the complex relative permittivity ($\varepsilon_r'$), whereas signal attenuation reflects an effective conductivity combining low-frequency ohmic ionic conduction ($\sigma_{\text{DC}}$) and frequency-dependent dipolar relaxation loss ($\varepsilon_r''$):

$$\sigma_{\text{eff}}(\omega) = \sigma_{\text{DC}} + \omega \varepsilon_0 \varepsilon_r''(\omega), \qquad \tan \delta = \frac{\sigma_{\text{eff}}(\omega)}{\omega \varepsilon_0 \varepsilon_r'(\omega)}$$

where $\omega = 2\pi f$ is angular frequency and $\varepsilon_0 = 8.854 \times 10^{-12}\text{ F/m}$. For magnetic properties, dimensionless SI volume susceptibility is related to mass-specific susceptibility via $\kappa = \rho_{\text{bulk}} \cdot \chi$.

### Table 1: Comprehensive Petrophysical Parameter Ranges (H1, H0, and H2)

| Hypothesis & Material State | Relative Permittivity $\varepsilon_r$ (50–500 MHz) | DC Conductivity $\sigma$ (mS/m) | DC Resistivity $\rho$ ($\Omega\cdot\text{m}$) | Volume Susceptibility $\kappa$ (SI) | Moisture, Frequency, Anisotropy & Evidence Notes |
|---|---|---|---|---|---|
| **H1: Dry preserved wood** (oven-dry to ~15% MC) | 2.2–3.0 at 50 MHz (0% MC); ~1.8–3.4 at 12% MC; anisotropic $\varepsilon_{r,\parallel}$ 2.5–3.4 vs. $\varepsilon_{r,\perp}$ 1.8–2.8 | $10^{-13}$–$10^{-12}$ (oven-dry) rising toward $10^{-4}$–$10^{-2}$ (air-dry) | $10^{15}$–$10^{16}$ (oven-dry), dropping $>10^{10}\times$ toward FSP | $-8\times 10^{-6}$ to $-3\times 10^{-6}$ | Strong orthotropic grain anisotropy: $\varepsilon_{r,\parallel}$ exceeds $\varepsilon_{r,R}$ and $\varepsilon_{r,T}$ by ~20–50%; DC conductivity ratio $L:R:T \approx 1.0:0.55:0.50$. |
| **H1: Moist to waterlogged wood** (30% FSP to >200% MC) | 2.6–4.1 at 30% FSP (50 MHz); 12–44 at high/full saturation | 0.1–1.0 at FSP; 3.7–20+ fully saturated | 1,000–10,000 at FSP; 50–270 fully waterlogged | $-1.1\times 10^{-5}$ to $-7\times 10^{-6}$ (positive if Fe-infiltrated) | Above ~30% FSP, free lumen water drives sharp $\varepsilon_r$ elevation; species/grain scatter reaches ~30%. |
| **H1: Decayed / decomposed wood** (fungal rot, wet vs. dry hollow) | 14–44 (moist rot at 500 MHz); 1–4 if dry hollow | 10–85+ (moist rot); <1 if dry hollow | 12–100 (moist rot); $>10^3$ if air-hollowed | $-9\times 10^{-6}$ to $10^{-4}$–$10^{-3}$ (biogenic magnetite) | Brown-rot fungi mobilize cations (K, Ca, Mg, Al, Na), cutting wood resistance ~86% even above 45% MC. Direct 50–500 MHz archaeological lab data remain sparse. |
| **H1: Mineralized / soil-replaced wood** ("soil stain") | 4–9 (dry silicified/calcified) to 10–30 (moist soil stain) | 0.5–10 (silicified) to 10–200+ (clay/humus-replaced) | 5–100 (soil-replaced) to 100–2,000+ (mineralized) | $-1.5\times 10^{-5}$ to $10^{-4}$–$2\times 10^{-3}$ | No direct 50–500 MHz lab measurements for partially mineralized archaeological timber; bounds converge on host soil. |
| **H1: Charred wood** ($T_{\text{pyr}}$ 350–1,000 °C) | 2–5 (dry biochar, 0.5–20 GHz); rises abruptly above 450–700 °C and with moisture | $<1$ ($T<500\,^\circ\text{C}$) to $10^3$–$10^6$ (600–1,000 °C monoliths) | $>10^3$ ($<500\,^\circ\text{C}$) down to $10^{-3}$–1 (600–1,000 °C) | Pure char $\approx -10^{-5}$; thermally altered Fe-ash/soil strongly ferrimagnetic | Conductivity jumps across 500–600 °C graphitization threshold via delocalized $\text{sp}^2$ carbon; crushed char loses continuity. |
| **H1: Bitumen / pitch-coated wood** | 2.0–4.0 (dry bitumen/wood); 6–10 wet composites | $10^{-6}$–$10^{-4}$ (intact binder); rises if breached | $10^7$–$10^9$ (plain bitumen); drops sharply if breached | $-1.0\times 10^{-5}$ to $-3\times 10^{-6}$ | mm–cm coatings are sub-resolution at 50–500 MHz ($\lambda/4 \ge 3\text{–}15\text{ cm}$) but preserve a dry insulating core. |
| **H0: Dry karstic limestone bedrock** | 4–9 (typical median 7.5–8.3) | 0.01–2.0 (typically 0.1–2.0; <0.5 massive) | 500–10,000+ (massive >2,000) | $-1.3\times 10^{-5}$ to $\sim 10^{-4}$ | Very low ohmic attenuation ($\alpha \approx 0.31\text{ dB/m}$ at $\sigma = 0.5\text{ mS/m}$) allows deep GPR penetration (>10 m below 100 MHz). |
| **H0: Wet / saturated karstic limestone** | 7–15 | 1–17 | 60–1,000 | $-1.3\times 10^{-5}$ to $\sim 10^{-4}$ | Water saturation slows EM velocity, increases conductive loss, and narrows contrast against moist timber. |
| **H0: Fractured limestone (epikarst)** | 3–7 (air-fissured) to 10–25+ (water/clay conduits) | 0.2–2 (air) to 20–100 (clay/water) | 10–50 (clay/water) to 500–5,000+ (air) | $-1.3\times 10^{-5}$ to $10^{-4}$–$10^{-3}$ | Fracturing expands anomaly volume and creates dense GPR diffraction clutter. |
| **H0: Air-filled karstic cavities / voids** | 1.0 | $\approx 0$ | $\to \infty$ (ERT >10,000–15,000) | $\approx 0$ | Bright positive-polarity GPR reflection ($R = +0.465$ in dry limestone) and extreme ERT resistive high overlapping dry wood and bitumen. |
| **H0: Dry clay-rich soil / fill** | 3–10 | 2–50 | 20–100+ | $-5\times 10^{-5}$ to $2\times 10^{-3}$ | Clay surface conduction (CEC) persists even at low moisture. |
| **H0: Wet clay-rich soil / fill** | 15–40 (karst mean ~18) | 50–1,000+ (typically 100–300) | 0.5–20 | $10^{-4}$–$2\times 10^{-3}$ | Dominant GPR barrier: ohmic $\alpha$ reaches 31–88 dB/m ($\delta = 0.10\text{–}0.28\text{ m}$), extinguishing returns below ~0.5–1.0 m. |
| **H0: Sandy / gravelly colluvium** | 2.8–6 (dry) to 12–30 (saturated) | 0.1–2 (dry) to 1–100 (saturated) | 10–10,000 | $-1.5\times 10^{-5}$ to $10^{-3}$ | Low ohmic loss when dry/damp, but cobbles cause intense scattering clutter at 250–500 MHz. |
| **H0: Buried modern metal (ferrous iron/steel)** | PEC limit ($|R| \to 1$, phase reversal) | Metallic conductor (modeled as PEC, $\sigma \to \infty$) | $\to 0$ | $\sim 1\text{–}100+$ (ferromagnetic steel/iron; Clark & Emerson, 1991; Billings et al., 2006) | Total GPR reflection with phase reversal, ERT short-circuiting, and sharp EMI in-phase / negative-quadrature anomaly. |
| **H2: Buried stone walls / foundations** | 4–10 | 0.2–20 | 50–5,000+ (dry limestone walls >500–2,000) | $-1.3\times 10^{-5}$ to $\sim 10^{-4}$ | Rectilinear geometry aids GPR when visible; dry limestone walls overlap dry wood in ERT and magnetometry. |
| **H2: Other timber / roots / peat** | 11–27 (living sapwood/roots); 40–70 (saturated peat) | 5–100 | 10–200+ | $-9\times 10^{-6}$ to $10^{-3}$ | Coarse tree roots (>1–2 cm) produce cylindrical GPR diffraction hyperbolas mimicking beams; peat mimics degraded timber fills. |

### Four Dominant Blind-Spot and Equifinality Regimes

1. **Homogenization & Contrast Collapse:** Waterlogged ($\varepsilon_r \approx 22$) or soil-replaced wood ($\varepsilon_r \approx 16$) inside wet clay/sand ($\varepsilon_r \approx 18\text{–}25$) yields near-zero reflection contrast ($|R| \approx 0.024\text{–}0.032$). Field analogue: at the Gjellestad Viking ship burial (Gustavsen et al., 2020), severe fungal decay turned most timber into an organic soil stain visible primarily as an attenuating elliptical zone rather than a bright wooden reflector.
2. **Conductive Attenuation Cutoff:** Dry/bitumen-coated wood beneath wet clay karst fill ($\sigma = 100\text{–}300\text{ mS/m}$) suffers 62–176 dB ohmic two-way loss across just 1 m depth despite strong interface reflectivity ($R = +0.485$). Simultaneously, conductive overburden shunts ERT current laterally and breaks EMI LIN validity ($\beta > 0.1\text{–}0.4$).
3. **Arid Low-Contrast & Scattering Clutter:** Dry wood ($\varepsilon_r \approx 2.2\text{–}3.5$) in dry sand/gravel or dry clay ($\varepsilon_r \approx 3.5\text{–}5.0$) has weak reflectivity ($R \approx +0.072, R^2 \approx 0.005$) buried under cobble diffraction clutter.
4. **Resistive & Conductive Equifinality:** Dry/bitumen wood, air voids ($>10^4\,\Omega\cdot\text{m}$), intact dry limestone ($>2,000\,\Omega\cdot\text{m}$), and stone walls all appear as indistinguishable resistive highs in ERT (and weak anomalies in EMI); conversely, wet decayed wood (12–100 $\Omega\cdot\text{m}$) overlaps clay/water karst conduits (<50 $\Omega\cdot\text{m}$).

---

## 2. Forward Modeling Best Practices & Open-Source Tools

### 2.1 GPR (`gprMax`, FDTD, 50–500 MHz)
- **Frequency vs. depth/resolution:** Rayleigh vertical resolution $\lambda/4 = v/(4f)$ yields 0.22 m at 100 MHz vs. 0.04 m at 500 MHz in damp colluvium ($\varepsilon_r = 12$). Lower frequencies (<100–200 MHz) are needed for 3–10 m karst penetration and suppressing epikarst clutter; dual-frequency (e.g., 100/500 MHz) is preferred, though surface GPR still misses purely vertical soil-filled fractures (Tao et al., 2022).
- **Physical realism (Giannakis et al., 2016):** Incorporate Peplinski–Ulaby–Dobson mixing fitted to multi-pole Debye dispersion + DC conductivity (Debye dispersion attenuates and downshifts scattered center frequency), fractal heterogeneity in moisture/clay/surface elevation, and calibrated antenna models where needed.
- **2D vs. 3D FDTD:** Spatial cell size $\le \lambda_{\min}/10$ (1–2 cm at 100–500 MHz) with CFL stability. Use 2D `gprMax` for fast parameter screening (noting infinite-strike and cylindrical $1/\sqrt{r}$ spreading) and GPU-accelerated 3D `gprMax` (Warren et al., 2019) / subgridding for targeted 3D geometries.

### 2.2 ERT (`pyGIMLi` / `SimPEG`, DC Resistivity)
- `pyGIMLi` provides unstructured triangular/tetrahedral FEM/FVM meshes conforming to irregular epikarst and curved hulls; `SimPEG` provides Tensor/OcTree FVM meshes within a unified multi-physics framework.
- Use **blocky ($\ell_1$ or mixed $\ell_p$) regularization** rather than smooth $\ell_2$ to preserve sharp soil–bedrock and target–cavity contrasts.
- **Array comparison:** Wenner gives highest SNR for horizontal strata; Wenner–Schlumberger balances vertical/lateral sensitivity; **Dipole–Dipole** gives sharpest lateral resolution for localized voids/structures (lowest SNR at high $n$); **Multiple Gradient / combined WS+DD** mitigates single-array blind spots (Dahlin & Zhou, 2004).
- Account for 3D out-of-plane karst artifacts, conductive clay screening, and fundamental resistive equifinality.

### 2.3 EMI (`SimPEG`, Multi-Coil FDEM such as DUALEM-421S)
- DUALEM-421S (~9 kHz; 1/2/4 m HCP and 1.1/2.1/4.1 m PRP) spans nominal LIN depths of exploration ~0.5–6.4 m.
- **LIN breakdown:** Exact induction number $\beta = s\sqrt{\pi f \mu_0 \sigma}$ at 9 kHz shows the 4 m coil exceeds $\beta = 0.1$ already at $\sigma \approx 18\text{ mS/m}$ ($\beta = 0.238$ at 100 mS/m, $0.413$ at 300 mS/m), underestimating $\text{EC}_a$ and overstating DOI. Use full nonlinear Maxwell forward solvers (`SimPEG`, 1D Hankel / 3D FVM) and exact sensor elevation $h$ with drift calibration.
- **Role of EMI:** Weak direct wood detector over resistive targets (Dabas et al., 2016); primary role is (1) mapping 3D overburden $\sigma$ to predict GPR attenuation, (2) mapping karst depressions/moisture conduits, and (3) screening ferromagnetic modern metal via in-phase ($\kappa_a$) channels.

---

## 3. Global Sensitivity Analysis & Bayesian Multi-Sensor Inference

### 3.1 Sensitivity Analysis (`SALib`)
1. **Latin Hypercube Sampling (LHS):** Uniform marginal space-filling coverage across 15–30 uncertain geometric/petrophysical parameters (McKay et al., 1979).
2. **Morris Elementary Effects Screening:** Screens parameters in $r(k+1)$ runs using $\mu^*$ (total sensitivity) and $\sigma$ (nonlinearity/interactions such as clay $\times$ moisture) (Morris, 1991; Campolongo et al., 2007).
3. **Sobol Variance Decomposition & Surrogates:** Quantifies main ($S_i$) and total ($S_{T_i}$) indices via Saltelli sampling ($N(k'+2)$ runs) or PCE/Kriging/neural surrogates (Sobol, 2001; Saltelli et al., 2010; Zhao et al., 2023). Sample independent latent physical inputs fed through coupled mixing laws (Peplinski/Archie) so physically correlated inputs do not distort variance attribution (Razavi et al., 2021).

### 3.2 Bayesian Hypothesis Comparison (H1 vs. H0 vs. H2) & Sensor Dependence
$$P(H_k \mid \mathbf{D}) = \frac{P(\mathbf{D} \mid H_k)\, P(H_k)}{\sum_{j \in \{0,1,2\}} P(\mathbf{D} \mid H_j)\, P(H_j)}, \qquad B_{10} = \frac{P(\mathbf{D} \mid H_1)}{P(\mathbf{D} \mid H_0)}$$

- **Conditional Independence Fallacy (Double-Counting):** Shared moisture ($\theta_w$) and clay ($C$) perturb GPR, ERT, and EMI simultaneously. In a trivariate Gaussian illustration ($\mathbf{x}=[2,2,2]^T$, $\boldsymbol{\mu}=[1.5,1.5,1.5]^T$, $\pi=0.001$), Naive Bayes ($\rho=0$) yields $B_{10}=277.27$ ($P=21.73\%$), whereas true shared-confounder correlation $\rho=0.5$ cuts this to $B_{10}=16.65$ ($1.64\%$) and $\rho=0.8$ to $B_{10}=8.70$ ($0.86\%$) — a **32-fold overstatement** of the Bayes factor.
- **Three Rigorous Fusion Architectures:** (1) Hierarchical latent-variable petrophysically coupled Bayesian likelihoods marginalized over shared subsurface state $\mathbf{Z}=(\theta_w, C, \sigma_w, z_{\text{rock}})$; (2) structural joint inversion (cross-gradient ERT–GPR) for empirical facies clustering; (3) parametric copula fusion (Iyengar et al., 2011) separating marginal likelihood ratios from cross-sensor tail dependence.

### 3.3 Validation & Low Base-Rate False-Alarm Control
- **Spatial Block Cross-Validation + Independent Test Grids:** Prevent spatial autocorrelation leakage while guarding against spatial-CV pessimism via independent test grids (Roberts et al., 2017; Wadoux et al., 2021).
- **PR-AUC over ROC-AUC alone:** Under extreme class imbalance ($\pi \in [10^{-4}, 10^{-2}]$), ROC-AUC masks 10× jumps in false alarms; report exact Average Precision / PR-AUC (Davis & Goadrich, 2006; Saito & Rehmsmeier, 2015).
- **PPV & Cluster-Wise FDR:** At $\pi = 0.001$ and $\text{Se} = 0.90$, $\text{FPR} = 0.05$ yields $\text{PPV} = 1.77\%$ (98.23% false alarms); achieving $\text{PPV} \approx 50\%$ requires $\text{FPR} \le 0.001$. Control multiplicity across coherent multi-pixel targets via Benjamini–Hochberg (1995), Benjamini–Yekutieli (2001), and spatial cluster-wise FDR (Benjamini & Heller, 2007).

---

## 4. Three-Column Literature Gap Comparison Table

| Literature Approach (Author, Year, DOI) | Key Limitation | Research Gap / Contribution Opportunity |
|---|---|---|
| Fediuk et al. (2020), [10.3390/geosciences10040146](https://doi.org/10.3390/geosciences10040146) | Modern undamaged wood in simplified homogeneous lacustrine hosts; no decay, bitumen, or karstic limestone. | Extend petrophysical priors across the full degradation spectrum inside heterogeneous karstic limestone–sediment hosts. |
| Gustavsen et al. (2020), [10.15184/aqy.2020.39](https://doi.org/10.15184/aqy.2020.39) | Qualitative single-sensor GPR discovery of degraded Gjellestad ship without forward UQ or false-alarm calibration. | Formalize degraded-wood attenuation and soil-stain signatures in 3D forward ensembles and probabilistic H1/H0/H2 classifiers. |
| Giannakis et al. (2016), [10.1109/JSTARS.2015.2468597](https://doi.org/10.1109/JSTARS.2015.2468597) | Realistic 3D dispersive `gprMax` framework targeted shallow 1.2–2.0 GHz landmines at high CPU cost (~2 hr/trace). | Adapt GPU-accelerated dispersive 3D/2D `gprMax` workflows to 1–5 m deep, 50–500 MHz orthotropic wood in karst. |
| Tao et al. (2022), [10.1002/vzj2.20172](https://doi.org/10.1002/vzj2.20172) | Qualitative visual integration of 100/500 MHz GPR and 2D ERT in karst; GPR blind to vertical fractures. | Couple GPR and ERT forward models with EMI conductivity priors in formal Bayesian H1 vs. H0 hypothesis testing. |
| Zhou et al. (2002), [10.1007/s00254-002-0594-z](https://doi.org/10.1007/s00254-002-0594-z) | 2D karst ERT array comparison omitting 3D out-of-plane artifacts and void–wood–masonry resistive equifinality. | Quantify 3D ERT resolution and probabilistic misclassification bounds in `pyGIMLi`/`SimPEG` for multi-array layouts. |
| Dabas et al. (2016), [10.1002/arp.1535](https://doi.org/10.1002/arp.1535) | Showed DUALEM-421S gives weak contrast over resistive targets vs. DC resistivity; no joint probabilistic fusion. | Deploy DUALEM-421S forward modeling in `SimPEG` to build overburden $\sigma$ priors predicting GPR attenuation and conditioning joint likelihoods. |
| Christiansen et al. (2016), [10.3390/rs8121022](https://doi.org/10.3390/rs8121022) | Nonlinear Maxwell DUALEM-421S inversion outperformed LIN, but restricted to 1D layered-earth models. | Implement 3D FVM FDEM forward modeling (`SimPEG`) over karstic clay pockets with coil-height uncertainty propagation. |
| Wainwright et al. (2014), [10.1016/j.cageo.2013.06.006](https://doi.org/10.1016/j.cageo.2013.06.006) | Paired Morris screening with variance-based GSA for single-physics hydrogeology under independent inputs. | Implement correlated-input Morris–Sobol GSA (`SALib`) across coupled GPR+ERT+EMI detectability metrics. |
| Zhao et al. (2023), [10.1016/j.ress.2023.109176](https://doi.org/10.1016/j.ress.2023.109176) | Deep surrogate accelerated GPR Sobol GSA for single-sensor radar without ERT/EMI or equifinality classes. | Train multi-output surrogates on LHS ensembles of `gprMax` + `pyGIMLi` + `SimPEG` for Sobol GSA and Bayesian evidence integration. |
| Kvamme (2006), [10.1002/arp.268](https://doi.org/10.1002/arp.268) | Multi-sensor archaeological integration operated on 2D rasters without forward physics or sensor-correlation correction. | Replace raster fusion with physics-based hierarchical Bayesian likelihoods separating shared moisture/clay variance from target contrast. |
| Brunetti et al. (2017), [10.1016/j.advwatres.2017.02.006](https://doi.org/10.1016/j.advwatres.2017.02.006) | Rigorous Bayes-factor model selection for crosshole GPR travel times using single-sensor ray physics. | Extend Bayes-factor selection to three-way H1/H0/H2 archaeological hypotheses fusing full-wave GPR, ERT, and EMI. |
| Iyengar et al. (2011), [10.1109/TSP.2011.2105483](https://doi.org/10.1109/TSP.2011.2105483) | Parametric copula framework for dependent multi-sensor hypothesis testing without spatial cluster FDR/PPV control. | Combine copula/hierarchical dependent fusion with spatial cluster-wise FDR (Benjamini & Heller, 2007) and PR-AUC validation. |

---

## Key References

*(Complete bibliography of 70+ peer-reviewed sources compiled during Week 1 literature review; core verified DOIs are cross-listed in `docs/kaynak_envanteri.md`.)*

- Altman, D. G., & Bland, J. M. (1994). Diagnostic tests 2: Predictive values. *BMJ*, 309(6947), 102. https://doi.org/10.1136/bmj.309.6947.102
- Annan, A. P. (2009). Electromagnetic principles of ground penetrating radar. In H. M. Jol (Ed.), *Ground Penetrating Radar: Theory and Applications* (pp. 3–40). Elsevier. https://doi.org/10.1016/B978-0-444-53348-7.00001-6
- Benjamini, Y., & Heller, R. (2007). False discovery rates for spatial signals. *JASA*, 102(480), 1272–1281. https://doi.org/10.1198/016214507000000941
- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate. *JRSS-B*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *The Annals of Statistics*, 29(4), 1165–1188. https://doi.org/10.1214/aos/1013699998
- Billings, S. D., Pasion, C., Walker, S., & Beran, L. (2006). Magnetic models of unexploded ordnance. *IEEE TGRS*, 44, 2115–2123. https://doi.org/10.1109/TGRS.2006.872905
- Binley, A., et al. (2015). The emergence of hydrogeophysics. *Water Resources Research*, 51(6), 3837–3866. https://doi.org/10.1002/2015WR017016
- Brunetti, C., Linde, N., & Vrugt, J. A. (2017). Bayesian model selection in hydrogeophysics. *Advances in Water Resources*, 102, 127–141. https://doi.org/10.1016/j.advwatres.2017.02.006
- Campolongo, F., Cariboni, J., & Saltelli, A. (2007). An effective screening design for sensitivity analysis of large models. *Environmental Modelling & Software*, 22(10), 1509–1518. https://doi.org/10.1016/j.envsoft.2006.10.004
- Capozzoli, L., et al. (2022). ERT and GPR prospecting applied to unsaturated and subwater analogue archaeological site. *Applied Sciences*, 12(3), 1126. https://doi.org/10.3390/app12031126
- Cardarelli, E., Cercato, M., Cerreto, A., & Di Filippo, G. (2010). Electrical resistivity and seismic refraction tomography to detect buried cavities. *Geophysical Prospecting*, 58(4), 685–695. https://doi.org/10.1111/j.1365-2478.2009.00854.x
- Cassidy, N. J. (2009). Electrical and magnetic properties of rocks, soils and fluids. In H. M. Jol (Ed.), *Ground Penetrating Radar: Theory and Applications* (pp. 41–72). https://doi.org/10.1016/B978-0-444-53348-7.00002-8
- Chalikakis, K., et al. (2011). Contribution of geophysical methods to karst-system exploration. *Hydrogeology Journal*, 19(6), 1169–1180. https://doi.org/10.1007/s10040-011-0746-x
- Christiansen, A. V., et al. (2016). Improved geoarchaeological mapping with electromagnetic induction instruments. *Remote Sensing*, 8(12), 1022. https://doi.org/10.3390/rs8121022
- Clark, D. A., & Emerson, D. W. (1991). Notes on rock magnetization characteristics. *Exploration Geophysics*, 22(3), 547–555. https://doi.org/10.1071/EG991547
- Cockett, R., Kang, S., Heagy, L. J., Pidlisecky, A., & Oldenburg, D. W. (2015). SimPEG. *Computers & Geosciences*, 85(A), 142–154. https://doi.org/10.1016/j.cageo.2015.09.015
- Dabas, M., Anest, A., Thiesson, J., & Tabbagh, A. (2016). Slingram EMI devices for characterizing resistive features (DualEM-421S). *Archaeological Prospection*, 23(3), 165–180. https://doi.org/10.1002/arp.1535
- Dahlin, T., & Zhou, B. (2004). A numerical comparison of 2D resistivity imaging with 10 electrode arrays. *Geophysical Prospecting*, 52(5), 379–398. https://doi.org/10.1111/j.1365-2478.2004.00423.x
- Davis, J., & Goadrich, M. (2006). The relationship between Precision-Recall and ROC curves. *ICML '06*, 233–240. https://doi.org/10.1145/1143844.1143874
- Doolittle, J. A., & Brevik, E. C. (2014). The use of electromagnetic induction techniques in soils studies. *Geoderma*, 223–225, 33–45. https://doi.org/10.1016/j.geoderma.2014.01.027
- Fediuk, A., Wilken, D., Wunderlich, T., & Rabbel, W. (2020). Physical parameters and contrasts of wooden objects in lacustrine environment. *Geosciences*, 10(4), 146. https://doi.org/10.3390/geosciences10040146
- Giannakis, I., Giannopoulos, A., & Warren, C. (2016). A realistic FDTD numerical modeling framework of GPR. *IEEE JSTARS*, 9(1), 37–51. https://doi.org/10.1109/JSTARS.2015.2468597
- Gustavsen, L., et al. (2020). Gjellestad: A newly discovered 'central place' in south-east Norway. *Antiquity*, 94(378), 1520–1537. https://doi.org/10.15184/aqy.2020.39
- Heagy, L. J., et al. (2017). A framework for simulation and inversion in electromagnetics. *Computers & Geosciences*, 107, 1–19. https://doi.org/10.1016/j.cageo.2017.06.018
- Herman, J., & Usher, W. (2017). SALib: An open-source Python library for sensitivity analysis. *JOSS*, 2(9), 97. https://doi.org/10.21105/joss.00097
- Hermans, T., & Irving, J. (2017). Facies discrimination with ERT using a probabilistic methodology. *Near Surface Geophysics*, 15(1), 13–25. https://doi.org/10.3997/1873-0604.2016047
- Iyengar, S. G., Varshney, P. K., & Damarla, T. (2011). A parametric copula-based framework for hypothesis testing using heterogeneous data. *IEEE TSP*, 59(5), 2308–2319. https://doi.org/10.1109/TSP.2011.2105483
- Kass, R. E., & Raftery, A. E. (1995). Bayes factors. *JASA*, 90(430), 773–795. https://doi.org/10.1080/01621459.1995.10476572
- Kvamme, K. L. (2006). Integrating multidimensional geophysical data. *Archaeological Prospection*, 13(1), 57–72. https://doi.org/10.1002/arp.268
- Loke, M. H., et al. (2013). Recent developments in the direct-current geoelectrical imaging method. *Journal of Applied Geophysics*, 95, 135–156. https://doi.org/10.1016/j.jappgeo.2013.02.017
- Martínez-Sala, R., et al. (2013). Assessment of the dielectric anisotropy in timber using GPR. *Construction and Building Materials*, 38, 903–911. https://doi.org/10.1016/j.conbuildmat.2012.09.052
- McKay, M. D., Beckman, R. J., & Conover, W. J. (1979). A comparison of three methods for selecting values of input variables. *Technometrics*, 21(2), 239–245. https://doi.org/10.1080/00401706.1979.10489755
- Morris, M. D. (1991). Factorial sampling plans for preliminary computational experiments. *Technometrics*, 33(2), 161–174. https://doi.org/10.1080/00401706.1991.10484804
- Razavi, S., et al. (2021). The future of sensitivity analysis. *Environmental Modelling & Software*, 137, 104954. https://doi.org/10.1016/j.envsoft.2020.104954
- Roberts, D. R., et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40(8), 913–929. https://doi.org/10.1111/ecog.02881
- Rücker, C., Günther, T., & Wagner, F. M. (2017). pyGIMLi. *Computers & Geosciences*, 109, 106–123. https://doi.org/10.1016/j.cageo.2017.07.011
- Saito, T., & Rehmsmeier, M. (2015). The Precision-Recall plot is more informative than the ROC plot. *PLoS ONE*, 10(3), e0118432. https://doi.org/10.1371/journal.pone.0118432
- Saltelli, A., et al. (2010). Variance based sensitivity analysis of model output. *Computer Physics Communications*, 181(2), 259–270. https://doi.org/10.1016/j.cpc.2009.09.018
- Sobol', I. M. (2001). Global sensitivity indices for nonlinear mathematical models. *Mathematics and Computers in Simulation*, 55(1–3), 271–280. https://doi.org/10.1016/S0378-4754(00)00270-6
- Tao, M., Chen, X., Cheng, Q., & Binley, A. (2022). Evaluating the joint use of GPR and ERT on mapping shallow subsurface features of karst critical zone. *Vadose Zone Journal*, 21(1), e20172. https://doi.org/10.1002/vzj2.20172
- Wadoux, A. M. J.-C., et al. (2021). Spatial cross-validation is not the right way to evaluate map accuracy. *Ecological Modelling*, 457, 109692. https://doi.org/10.1016/j.ecolmodel.2021.109692
- Wainwright, H. M., et al. (2014). Making sense of global sensitivity analyses. *Computers & Geosciences*, 65, 84–94. https://doi.org/10.1016/j.cageo.2013.06.006
- Warren, C., Giannopoulos, A., & Giannakis, I. (2016). gprMax. *Computer Physics Communications*, 209, 163–170. https://doi.org/10.1016/j.cpc.2016.08.020
- Warren, C., et al. (2019). A CUDA-based GPU engine for gprMax. *Computer Physics Communications*, 237, 208–218. https://doi.org/10.1016/j.cpc.2018.11.007
- Xu, H., et al. (2019). Effects of brown-rot decay on the electrical resistance of wood. *BioResources*, 14(3), 6134–6145. https://doi.org/10.15376/biores.14.3.6134-6145
- Zhao, Y., et al. (2023). A global–local attention network for uncertainty analysis of GPR modeling. *Reliability Engineering & System Safety*, 234, 109176. https://doi.org/10.1016/j.ress.2023.109176
- Zhou, W., Beck, B. F., & Adams, A. L. (2002). Effective electrode array in mapping karst hazards in ERT. *Environmental Geology*, 42(8), 922–928. https://doi.org/10.1007/s00254-002-0594-z
