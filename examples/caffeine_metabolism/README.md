# Caffeine Metabolism: Three Coffees a Day

A chain of four first order reactions running in a closed, well stirred batch. \
The body is treated as one tank of 5.8 kg of blood, and caffeine works its way down the chain to excretion while the subject drinks coffee at:
- 08:00
- 09:00
- 12:00 every day.


## The Model

Caffeine is not destroyed in one step. It is dealkylated to paraxanthine, 1-methylxanthine and 1-methyluric acid before it leaves the body. \
Every step is first order on molality. Each coffee adds 95 mg of caffeine, about one strong cup, which works out to roughly  84 umol/kg spread through the blood.

| Description                  | Enzyme                | Half-Life |
|--------------------------------------|-----------------------|-----------|
| Caffeine to Paraxanthine             | CYP1A2                | 5 h       |
| Paraxanthine to 1-Methylxanthine     | CYP1A2, partly CYP2A6 | 7 h       |
| 1-Methylxanthine to 1-Methyluric Acid | Xanthine Oxidase      | 3 h       |
| 1-Methyluric Acid out                | Renal, No Enzyme      | 10 h      |


Stochiometry
- $\text{Caffeine} \rightarrow \text{Paraxanthine} $
- $\text{Paraxanthine} \rightarrow \text{1-methylxanthine}$
- $\text{1-methylxanthine} \rightarrow \text{1-methyluric acid}$
- $\text{1-methyluric acid}  \rightarrow \text{Waste}$

Rate Laws
- $r_1 = \frac{\text{ln}{2}}{5 \cdot 3600} \cdot c_{\text{Caffeine}}$
- $r_2 = \frac{\text{ln}{2}}{7 \cdot 3600} \cdot c_{\text{Paraxanthine}}$
- $r_3 = \frac{\text{ln}{2}}{3 \cdot 3600} \cdot c_{\text{1-Methylxanthine}}$
- $r_4 = \frac{\text{ln}{2}}{10 \cdot 3600} \cdot c_{\text{1-Methyluric Acid}}$

Were,
- $c_{i}$ are the molarity $[kmol \cdot m^{-3}]$ of specie $i$
- $r_k$ are the reaction rate $[kmol \cdot m^{-3} \cdot s^{-1}]$ of reaction $k$


## What to look for

Figure 2 shows day 19, by which point the opening transient has washed out and each day repeats the one before.  \
Caffeine tops out at 195 umol/kg just after the third coffee and is down to 14 by morning. \
Paraxanthine does not peak until late afternoon, hours after the last cup. \
The chain does not empty overnight. 1-methyluric acid has the longest half-life of the four and barely moves across the whole day.



## Running It

Install the library first, from the repository root:

```
pip install -e .
```

Then, from anywhere:

```
python examples/caffeine_metabolism/caffeine_metabolism.py
```

