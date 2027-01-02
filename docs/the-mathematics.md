# The Mathematics

Reactions in a liquid run at wildly different speeds. A fast reaction is described by an equilibrium constant, which is an algebraic equation. A slow one is described by a rate law, which is a differential equation. Force the fast ones into rate form and the system turns stiff; leave them out and the chemistry is wrong.

This page is how testlablib avoids that choice. It rests on three things:

- Conservation laws need not be written down. Reactions only move the composition along the stoichiometry, so everything orthogonal to it is conserved, and an SVD finds it.
- The equilibrium problem is smaller than it looks. The unknowns are the reaction extents, not the species.
- A solved equilibrium returns its own derivatives. Newton's method had to invert the Jacobian anyway, and that inverse is a table of sensitivities.

The third is what carries the library. It lets an equilibrium calculation sit inside a differential equation, so a stirred tank marching in time and a plug flow reactor marching in space become the same calculation, both holding equilibrium constraints and slow kinetics at once.

Throughout, $N$ is the number of species and $N_{r}$ the number of reactions. Indices are

- $\alpha,\beta$ — species, $\alpha \in \left\{ 0,\ldots,N - 1 \right\}$
- $u,v$ — reactions, $u \in \left\{ 0,\ldots,N_{r} - 1 \right\}$
- $i,j$ — conserved quantities, $i \in \left\{ 0,\ldots,N - N_{r} - 1 \right\}$

A repeated index is summed over. Indices appearing on both sides are free.

## Definitions

### Equilibrium Constants

Equilibrium constants are normally tabulated against molality or molar fraction. They are converted to mass fractions once, when the system is set up.

After the conversion the constant is no longer a function of temperature alone; it picks up a weak dependence on composition through the activity coefficients and the solvent mass fraction. In the partial derivatives below it is nonetheless treated as a function of temperature only.

### Matrices

$\mathbf{\nu}$ holds the stoichiometric coefficients, negative for reactants and positive for products, with shape $N \times N_{r}$. $\mathbf{R}$ is the same matrix scaled by molar mass, which converts a reaction extent into a change in mass fraction. $\mathbf{\nu}$ is unitless, so $\mathbf{R}$ carries $\frac{kg}{kmol}$.

$R_{\alpha u} = M_{\alpha}\nu_{\alpha u}$ , $\left\lbrack \frac{kg\ specie}{kmol\ rxn} \right\rbrack = \left\lbrack \frac{kg\ specie}{kmol\ specie} \right\rbrack \bullet \left\lbrack \frac{kmol\ specie}{kmol\ rxn} \right\rbrack$

### Conservation Laws Without Writing Any

Let $dr_{u}$ be the extent of each reaction, in kmol reaction per kg solution. The reactions can only move the composition in the directions spanned by $\mathbf{R}$.

$dw_{\alpha} = R_{\alpha u} \bullet dr_{u}$ , $\left\lbrack \frac{kg\ specie}{kg\ sol} \right\rbrack = \left\lbrack \frac{kg\ specie}{kmol\ rxn} \right\rbrack \bullet \left\lbrack \frac{kmol\ rxn}{kg\ sol} \right\rbrack$

So any direction orthogonal to every column of $\mathbf{R}$ cannot change, no matter what the reactions do. There are $N - N_{r}$ such directions, and each one is a conservation law.

$b_{i} \equiv A_{i\alpha}w_{\alpha}$

$db_{i} = A_{i\alpha}{dw}_{\alpha}$ , $dw_{\alpha} = R_{\alpha u} \bullet dr_{u}$

$db_{i} = A_{i\alpha}R_{\alpha u} \bullet dr_{u}$ , $A_{i\alpha}R_{\alpha u} = 0$

$db_{i} = 0$

$\mathbf{A}$ is therefore any basis for the null space of $R^{T}$, and Singular Value Decomposition gives one directly: the first $N_{r}$ columns of $\mathbf{U}$ span the same space as $\mathbf{R}$, the remaining $N - N_{r}$ are orthogonal to it. QR-decomposition works equally well. No element or charge balance is ever written down.

$U,D,V^{T} = SVD(R)$

$A_{i\alpha} = U_{\alpha,i + N_{r}}$

## Liquid Equilibrium (Isothermal)

### Newton's Method (I)

The $N_{r}$ equilibrium constraints and the $N - N_{r}$ conservation laws together make $N$ equations in the $N$ unknown mass fractions. The constraints are written in logarithmic form, which converges far better than the product form.

$f_{u} = \ln K_{u} - \nu_{\alpha u}\ln w_{\alpha}$

$f_{i} = A_{i\alpha}w_{\alpha} - b_{i,init}$

With the equilibrium constants held as true constants, the Jacobian is immediate. It is stacked the same way as $\mathbf{f}$, equilibrium rows above conservation rows.

$\frac{\partial f_{u}}{\partial w_{\beta}} = - \frac{\nu_{\beta u}}{w_{\beta}}$ , no sum over $\beta$

$\frac{\partial f_{i}}{\partial w_{\beta}} = A_{i\beta}$

The step is damped by $lr$ and floored to keep every mass fraction positive.

$\mathrm{\Delta}w_{\alpha} = - lr \bullet \left( \frac{\partial f_{\alpha}}{\partial w_{\beta}} \right)^{- 1} \bullet f_{\beta}$ , $0 < lr \leq 1$

$w_{\alpha} = \max\left\{ \varepsilon,w_{\alpha} + \mathrm{\Delta}w_{\alpha} \right\}$ , $\varepsilon \approx 10^{- 16}$

### Newton's Method (II)

That inverts an $N \times N$ matrix every iteration, and most of the work is wasted. The composition can only move along the columns of $\mathbf{R}$, so searching in $N$ dimensions is searching a space the system cannot reach.

Track the reaction extents instead. The unknowns drop from the number of species to the number of reactions, and the matrix to be inverted with them, from $N \times N$ to $N_{r} \times N_{r}$. The conservation laws then come for free: any step of the form $\mathrm{\Delta}w_{\alpha} = R_{\alpha u}\mathrm{\Delta}r_{u}$ already lies in the subspace where they hold, so they need only be satisfied by the starting composition. Only the equilibrium constraints remain.

$f_{u} = \ln K_{u} - \nu_{\alpha u}\ln w_{\alpha}$

The update rule follows from the chain rule.

$\mathrm{\Delta}w_{\alpha} = R_{\alpha u}\mathrm{\Delta}r_{u}$ , $\mathrm{\Delta}r_{u} = - lr \bullet \left( \frac{\partial f_{u}}{\partial r_{v}} \right)^{+}f_{v}$

$\mathrm{\Delta}w_{\alpha} = - lr \bullet R_{\alpha u}\left( \frac{\partial f_{u}}{\partial r_{v}} \right)^{+}f_{v}$ , $\frac{\partial f_{u}}{\partial r_{v}} = \frac{\partial f_{u}}{\partial w_{\alpha}}\frac{\partial w_{\alpha}}{\partial r_{v}}$

$\mathrm{\Delta}w_{\alpha} = - lr \bullet R_{\alpha u}\left( \frac{\partial f_{u}}{\partial w_{\beta}}\frac{\partial w_{\beta}}{\partial r_{v}} \right)^{+}f_{v}$ , $\frac{\partial w_{\alpha}}{\partial r_{v}} = R_{\alpha v}$

$\mathrm{\Delta}w_{\alpha} = - lr \bullet R_{\alpha u}\left( \frac{\partial f_{u}}{\partial w_{\beta}}R_{\beta v} \right)^{+}f_{v}$

$r_{u} = r_{u} + \tau \bullet \mathrm{\Delta}r_{u}$ , $w_{\alpha} = w_{\alpha,init} + R_{\alpha u} \bullet r_{u}$

The price is that a full Newton step can now overshoot into negative mass fractions. $\tau$ is the largest fraction of the step that keeps every species positive.

$\tau_{\alpha} = - \frac{w_{\alpha}}{\mathrm{\Delta}w_{\alpha}}$

$\tau_{\alpha} = 1 \bullet \left( \tau_{\alpha} < 0 \right) + \tau_{\alpha}\left( \tau_{\alpha} > 0 \right)$

$\tau = \min_{\alpha}\tau_{\alpha}$

$\tau = \min\left\{ \tau,1 \right\}$

## Liquid CSTR (Isothermal)

Here is where the two kinds of reaction meet.

Let ${\widehat{r}}_{u}$ be the reaction extent and $r_{u}$ the reaction rate in $\frac{kmol}{m3.s}$. Extent relates to composition exactly as in the equilibrium calculation.

$w_{\alpha} = w_{in,\alpha} + R_{\alpha u} \bullet {\widehat{r}}_{u}$ , $\left\lbrack \frac{kg\ specie}{kg\ sol} \right\rbrack = \left\lbrack \frac{kg\ specie}{kmol\ rxn} \right\rbrack \bullet \left\lbrack \frac{kmol\ rxn}{kg\ sol} \right\rbrack$

Let $V$ be the reactor volume and $\dot{m}$ the liquid mass flow in and out. Start by pretending every reaction is a rate reaction, the fast ones merely having very large rates. Conservation of mass gives.

$\rho V\frac{d}{dt}w_{\alpha} = \dot{m}\left( w_{in,\alpha} - w_{\alpha} \right) + VM_{\alpha}r_{u}\nu_{\alpha u}$ , $R_{\alpha u} = M_{\alpha}\nu_{\alpha u}$

$\rho V\frac{d}{dt}w_{\alpha} = \dot{m}\left( w_{in,\alpha} - w_{\alpha} \right) + Vr_{u}R_{\alpha u}$ , ${dw}_{\alpha} = R_{\alpha u}d{\widehat{r}}_{u}$

$\rho VR_{\alpha u}\frac{d}{dt}{\widehat{r}}_{u} = \dot{m}\left( w_{in,\alpha} - w_{\alpha} \right) + Vr_{u}R_{\alpha u}$ , $w_{\alpha} = w_{in,\alpha} + R_{\alpha u} \bullet {\widehat{r}}_{u}$

$\rho VR_{\alpha u}\frac{d}{dt}{\widehat{r}}_{u} = - \dot{m} \bullet R_{\alpha u} \bullet {\widehat{r}}_{u} + Vr_{u}R_{\alpha u}$

$\frac{d}{dt}{\widehat{r}}_{u} = - \frac{\dot{m}}{V\rho} \bullet {\widehat{r}}_{u} + \frac{1}{\rho}r_{u}$

At steady state the time derivative vanishes.

$\frac{V}{\dot{m}}r_{u} = {\widehat{r}}_{u}$

Rewritten as a constraint.

$f_{u} = r_{u} - \frac{\dot{m}}{V}{\widehat{r}}_{u}$ , ${\widehat{r}}_{u} = R_{u\alpha}^{+}\left( w_{\alpha} - w_{\alpha,init} \right)$

$f_{u} = r_{u} - \frac{\dot{m}}{V}R_{u\alpha}^{+}\left( w_{\alpha} - w_{\alpha,init} \right)$

### Objective Functions

Now let the rate run away to infinity. The extent stays finite, bounded by the mass available, so the residence-time term becomes insignificant beside $r_{u}$ and drops out. What is left is the equilibrium constraint.

**The equilibrium constraint is what the rate equation becomes when the rate goes to infinity.** One reactor, one system of equations, one row per reaction, and the row takes the form its reaction deserves.

$f_{u} = \ln K_{u} - \nu_{\alpha u}\ln w_{\alpha}$ , instantaneous

$f_{u} = r_{u} - \frac{\dot{m}}{V}R_{u\alpha}^{+}\left( w_{\alpha} - w_{\alpha,init} \right)$ , rate reaction

$f_{i} = A_{i\alpha}w_{\alpha} - b_{i,init}$ , conservation

$f_{T} = \frac{1}{c_{p}} \bullet {\mathrm{\Delta}h}_{u} \bullet R_{u\alpha}^{+}\left( w_{\alpha} - w_{\alpha,init} \right) - \mathrm{\Delta}T$ , energy

The conservation and energy rows are the ones from the equilibrium calculation, and the same Newton iteration solves the lot.

### Partial Derivatives

Energy balance with respect to mass fractions.

$\frac{\partial}{\partial w_{\beta}}f = \frac{\partial}{\partial w_{\beta}}\left\{ \frac{1}{c_{p}} \bullet {\mathrm{\Delta}h}_{u} \bullet R_{u\alpha}^{+}\left( w_{\alpha} - w_{\alpha,init} \right) - \mathrm{\Delta}T \right\}$

$\frac{\partial}{\partial w_{\beta}}f = \frac{1}{c_{p}} \bullet {\mathrm{\Delta}h}_{u} \bullet R_{u\alpha}^{+} \bullet \delta_{\alpha\beta}$

$\frac{\partial}{\partial w_{\beta}}f = \frac{1}{c_{p}} \bullet {\mathrm{\Delta}h}_{u} \bullet R_{u\beta}^{+}$

And with respect to temperature.

$\frac{\partial}{\partial T}f = - 1$

## The Sensitivity Matrices

Everything so far has been steady state, where both kinds of reaction sit in one algebraic system. Marching through time, or along a reactor, is a different matter.

Integrating the fast reactions as ordinary rate reactions would pin the step to the fastest reaction in the mixture, many orders of magnitude shorter than anything the slow reactions require. So the fast reactions stay algebraic, exactly as in the equilibrium calculation, and only the slow ones are integrated. What is integrated is not the composition but the quantities the fast reactions cannot change.

Let $\nu^{*}$ and $R^{*}$ come from the non-instantaneous reactions alone, and $\nu^{'}$ and $R^{'}$ from the instantaneous ones alone. Let $I$ be the number of instantaneous reactions. $A^{'}$ is built exactly as $\mathbf{A}$ was, but from $R^{'}$, giving $N - I$ quantities the instantaneous reactions leave alone.

$A_{i\alpha}^{'}R_{\alpha u}^{'} = 0$ , $b_{i}^{'} \equiv A_{i\alpha}^{'}w_{\alpha}$

That leaves one question: having marched $b^{'}$ forward, how do the individual concentrations follow? Let $H^{'}$ be the inverse of the Jacobian of the instantaneous system, the $I$ equilibrium constraints stacked on the $N - I$ conservation laws.

$H_{\alpha\beta}^{'} = \left( \frac{\partial f_{\beta}^{'}}{\partial w_{\alpha}} \right)^{- 1}$

Newton's method had to form that inverse anyway in order to take a step. Read column by column it is a table of partial derivatives, and its last $N - I$ columns are precisely the sensitivity wanted.

$\frac{\partial w_{\alpha}}{\partial b_{i}^{'}} = H_{\alpha,i + I}^{'}$

$\frac{\partial w_{\alpha}}{\partial T} = - H_{\alpha u}^{'}\left( \frac{1}{K_{u}}\frac{\partial K_{u}}{\partial T} \right)$ , used by the adiabatic variant only

So the equilibrium calculation gives back two things for the price of one. The composition, and how that composition shifts when something pushes on it. The second is exactly what a differential equation needs.

$\frac{d}{dt}w_{\alpha} = \frac{\partial w_{\alpha}}{\partial b_{i}^{'}}\frac{d}{dt}b_{i}^{'}$

The independent variable is not mentioned anywhere in that expression. Time, reactor length, stage number, it makes no difference.

## Liquid CSTR (Isothermal, Dynamic)

Conservation of mass, with only the slow reactions as a source term.

$\rho V\frac{d}{dt}w_{\alpha} = \dot{m}\left( w_{in,\alpha} - w_{\alpha} \right) + VR_{\alpha u}^{*}r_{u}$ , $R_{\alpha u}^{*} = M_{\alpha}\nu_{\alpha u}^{*}$

$\frac{d}{dt}w_{\alpha} = \frac{\dot{m}}{\rho V}\left( w_{in,\alpha} - w_{\alpha} \right) + \frac{1}{\rho}R_{\alpha u}^{*}r_{u}$

Projecting onto $A^{'}$ gives the rate of change of the conserved quantities, which is the equation actually integrated.

$\frac{d}{dt}b_{i}^{'} = \frac{1}{\rho}A_{i\alpha}^{'}\left\{ \frac{\dot{m}}{V}\left( w_{in,\alpha} - w_{\alpha} \right) + R_{\alpha u}^{*}r_{u} \right\}$

### The Whole Thing In One Line

Substituting the sensitivity matrix back in gives the equation the solver actually integrates.

$$\frac{d}{dt}w_{\alpha} = \frac{1}{\rho}\frac{\partial w_{\alpha}}{\partial b_{i}^{'}}A_{i\beta}^{'}\left\{ \frac{\dot{m}}{V}\left( w_{in,\beta} - w_{\beta} \right) + R_{\beta u}^{*}r_{u} \right\}$$

Read it from the inside out.

- $R_{\beta u}^{*}r_{u}$ — the slow reactions, doing whatever their rate laws say.
- $\frac{\dot{m}}{V}\left( w_{in,\beta} - w_{\beta} \right)$ — what flows in, less what flows out.
- The brace, taken together — how the composition would move if the fast reactions did not exist.
- $A_{i\beta}^{'}$ — throws away every part of that motion the fast reactions would instantly undo, and keeps only what they cannot touch.
- $\frac{\partial w_{\alpha}}{\partial b_{i}^{'}}$ — the equilibrium solver's own inverted Jacobian, putting the fast reactions back, already at equilibrium.
- $\frac{1}{\rho}$ — units.

Flow, slow kinetics, fast equilibrium and the conservation structure, all inside a single time derivative, with the fast time scale removed rather than resolved. No part of it has to be solved separately and no part of it makes the system stiff.

And $t$ appears nowhere on the right hand side. Exchange it for $z$ and the same equation runs a plug flow reactor down its length.

### Step Size and Drift

The step is capped so no species changes by more than 10 % of its current amount, where $m_{\alpha}$ is the mass of species $\alpha$ in the reactor.

$\mathrm{\Delta}t = \min\left\{ 0.1 \bullet \min_{\alpha}\frac{m_{\alpha}}{\left| \frac{d}{dt}m_{\alpha} \right|}\ ,\ t_{end} - t\ ,\ \mathrm{\Delta}t_{max} \right\}$

The projection onto $b^{'}$ holds the equilibrium constraints only to first order. The drift is cleaned up by a Newton step at the end of each time step, rather than by shortening $\mathrm{\Delta}t$.

$w_{\alpha} = w_{\alpha} - lr \bullet H_{\alpha\beta}^{'}f_{\beta}$

## Liquid PFR (Isothermal)

A plug flow reactor marches along its length instead of through time. Nothing else changes. Working in species mass flows $\left( {\dot{m}}_{\alpha} \right)$ rather than mass fractions, with $A_{cross}$ the cross-sectional area, the slow reactions give the source term.

$\frac{d}{dz}{\dot{m}}_{\alpha} = A_{cross}R_{\alpha u}^{*}r_{u}$

The conserved quantities in flow units follow as before.

$B_{i} \equiv A_{i\alpha}^{'}{\dot{m}}_{\alpha}$ , $\frac{d}{dz}B_{i} = A_{i\alpha}^{'}\frac{d}{dz}{\dot{m}}_{\alpha}$

And the species follow from the same sensitivity matrix, with $z$ in place of $t$.

$\frac{\partial{\dot{m}}_{\alpha}}{\partial B_{i}} = H_{\alpha,i + I}^{'}$

$\frac{d}{dz}{\dot{m}}_{\alpha} = \frac{\partial{\dot{m}}_{\alpha}}{\partial B_{i}}A_{i\beta}^{'}A_{cross}R_{\beta u}^{*}r_{u}$

The step in $z$ is capped the same way, and the same Newton step holds the equilibrium constraints. A stirred tank in time and a plug flow reactor in space are one calculation, each carrying equilibrium constraints and slow kinetics together.
