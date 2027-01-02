# HPTA Axis: The Male Hormone Feedback Loop


The model
- The hypothalamus releases GnRH
- The pituitary answers with LH
- The testes answer with testosterone
- Testosterone (and Estrogen) suppresses the hypothalamus again.

Note
- The model is thrown out there as a toy example and not to be taken too seriously


## Species

| Specie  | $M$ $[kg \cdot kmol^{-1}]$ | Description                           |
|---------|---|---------------------------------------|
| H2O     | 18 | Solvent                               |
| GnRH    | 1182 | Gonadotropin releasing hormone        |
| LH      | 30000 | Luteinizing hormone                   |
| T       | 288.42 | Testosterone                          |
| E2      | 272.38 | Estradiol                             |
| AR      | 99000 | Androgen receptor, unbound            |
| T-AR    | 99288.42 | Testosterone on the androgen receptor |
| ER      | 66000 | Estrogen receptor, unbound            |
| E2-ER   | 66272.38 | Estradiol on the estrogen receptor    |
| SHBG    | 95000 | Sex hormone binding globulin, unbound |
| T-SHBG  | 95288.42 | Testosterone on SHBG                  |
| E2-SHBG | 95272.38 | Estradiol on SHBG                     |
| Albumin | 66500 | Albumin, unbound                      |
| T-Alb   | 66788.42 | Testosterone on albumin               |
| E2-Alb  | 66772.38 | Estradiol on albumin                  |


## Reactions


| #  | Reaction | Rate Law / Equilibrium Constant |
|----|---|---|
| 1  | $\emptyset \rightarrow \text{GnRH}$ | $r_1 = k_0 \cdot \text{circ}(t) \cdot \frac{[\text{AR}]}{[\text{AR}]_{tot}} \cdot \frac{[\text{ER}]}{[\text{ER}]_{tot}}$ |
| 2  | $\text{GnRH} \rightarrow \emptyset$ | $r_2 = \frac{\ln 2}{5 \cdot 60} \cdot c_{\text{GnRH}}$ |
| 3  | $\emptyset \rightarrow \text{LH}$ | $r_3 = 5 \cdot 10^{-4} \cdot c_{\text{GnRH}}$ |
| 4  | $\text{LH} \rightarrow \emptyset$ | $r_4 = \frac{\ln 2}{25 \cdot 60} \cdot c_{\text{LH}}$ |
| 5  | $\emptyset \rightarrow \text{T}$ | $r_5 = k_T \cdot c_{\text{LH}}$ |
| 6  | $\text{T} \rightarrow \text{E}_2$ | $r_6 = 9.05 \cdot 10^{-8} \cdot c_{\text{T,bio}}$ |
| 7  | $\text{T} \rightarrow \emptyset$ | $r_7 = \frac{\ln 2}{4 \cdot 3600} \cdot c_{\text{T,bio}}$ |
| 8  | $\text{E}_2 \rightarrow \emptyset$ | $r_8 = \frac{\ln 2}{13 \cdot 3600} \cdot c_{\text{E2,bio}}$ |
| 9  | $\text{T} + \text{AR} \rightleftharpoons \text{T-AR}$ | $1.00 \cdot 10^{9}$ |
| 10 | $\text{T} + \text{SHBG} \rightleftharpoons \text{T-SHBG}$ | $1.00 \cdot 10^{9}$ |
| 11 | $\text{T} + \text{Alb} \rightleftharpoons \text{T-Alb}$ | $3.60 \cdot 10^{4}$ |
| 12 | $\text{E}_2 + \text{ER} \rightleftharpoons \text{E}_2\text{-ER}$ | $5.0 \cdot 10^{11}$ |
| 13 | $\text{E}_2 + \text{SHBG} \rightleftharpoons \text{E}_2\text{-SHBG}$ | $3.14 \cdot 10^{8}$ |
| 14 | $\text{E}_2 + \text{Alb} \rightleftharpoons \text{E}_2\text{-Alb}$ | $4.21 \cdot 10^{4}$ |


The function $\text{circ}(t)$ is the circadian drive from the suprachiasmatic nucleus, a dimensionless multiplier on GnRH release:

$\text{circ}(t) = 1 + 0.4 \cdot \cos\left(\frac{2 \pi (t - 2)}{24}\right)$

The time $t$ is the local hour. It averages to 1 over 24 h, so it shapes the day without moving the daily mean drive.




## How the Parameters Were Obtained

1. **Tuned.** $k_0$ and the circadian amplitude 0.4, turned up or down until LH sat in the normal range and the day had about the right amount of swing in it.
2. **Guess.** 5 min. [5] says 2-4 min, so this is a little slow.
3. **Tuned.** Turned up or down until LH sat in the normal range. The real response flattens off at high GnRH, but GnRH never gets that high here, so a straight line does the job without adding two more numbers nobody has measured.
4. **Guess.** LH actually disappears in two stages, 13 min and 97 min [4]. One pool at 25 min splits the difference.
5. **Tuned.** $k_T$, turned up or down until testosterone sat in the normal range.
6. **Tuned.** Turned up or down until estradiol sat in the normal range.
7. **Guess.** 4 h for the whole body. Inject a pulse of testosterone and it clears much faster than that - 14 min for the bioavailable part [6].
8. **Guess.** 13 h is how long an estradiol tablet lasts, which is not the same thing as how fast the body clears what it makes itself. Injected estradiol goes in 0.5-2 h.
9. **Guess.** Binds about 3 to 10 times weaker than the measured value [7].
10. **Measured** [1].
11. **Measured** [1].
12. **Made up, on purpose.** There is nowhere near enough free estradiol in blood to occupy the receptor properly. The estradiol that does the job is made in the brain itself [4], and this model has no brain in it, so the number is stretched to stand in for a much higher concentration in there.
13. **Measured** [2].
14. **Measured** [2].


## Initial Concentrations


| | Amount | |
|---|---|---|
| SHBG | 36.89 nmol/l | **Measured** [3] |
| Albumin | 43 g/l | **Measured** [3] |
| AR | $1.0 \cdot 10^{-10}$ $kmol \cdot m^{-3}$ | **Made up.** Only the occupied fraction feeds back, so any small amount works as long as the receptors are too few to soak up much hormone |
| ER | $1.0 \cdot 10^{-12}$ $kmol \cdot m^{-3}$ | **Made up**, as above |


## Definitions

**Free**
- $\text{T}_{free} = \text{T}$
- $\text{E2}_{free} = \text{E2}$


**Bioavailable**
- $\text{T}_{bio} = \text{T} + \text{T-Alb}$
- $\text{E2}_{bio} = \text{E2} + \text{E2-Alb}$


**Total**
- $\text{T}_{tot} = \text{T} + \text{T-Alb} + \text{T-SHBG} + \text{T-AR}$
- $\text{E2}_{tot} = \text{E2} + \text{E2-Alb} + \text{E2-SHBG} + \text{E2-ER}$


**Receptor pools**
- $[\text{AR}]_{tot} = \text{AR} + \text{T-AR}$
- $[\text{ER}]_{tot} = \text{ER} + \text{E2-ER}$





## Sources

1. Vermeulen, Verdonck & Kaufman (1999), J Clin Endocrinol Metab; Mazer (2009), Steroids.
2. Sodergard, Backstrom, Shanbhag & Carstensen (1982), J Steroid Biochem.
3. UK Biobank, via the SHBG review (2024).
4. Keenan & Veldhuis (1998), Am J Physiol 275:E157.
5. Ehlers & Halvorson (2013), Glob Libr Women's Med, DOI 10.3843/GLOWM.10285.
6. Veldhuis, Keenan, Liu & Takahashi (2010), Kinetics of Removal of Intravenous Testosterone Pulses in Normal Men, PMID 20089549.
7. IUPAC, Pure Appl Chem 75(11):1685 (2003).



## Running It

Install the library first, from the repository root:

```
pip install -e .
```

Then, from anywhere:

```
python examples/hpta_axis/hpta_axis.py
```
