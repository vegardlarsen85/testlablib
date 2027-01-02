# %% [markdown]
# # Caffeine metabolism: three coffees a day
#
# A chain of first order reactions running in a closed, well stirred batch - which is what
# the body looks like to a process simulator if you are willing to treat all 5.8 kg of
# blood as one tank.
#
# Caffeine is not destroyed in one step. It is dealkylated to paraxanthine, then on to
# 1-methylxanthine and 1-methyluric acid before it leaves. Each step has its own rate, and
# because the steps are sequential the metabolites peak later than the parent compound and
# hang around after it is gone.
#
# **What this example demonstrates**
#
# - `LiquidStream` subclassed into a reusable feed definition
# - `add_rxn_reversible` for rate based reactions, chained so the product of one is the
#   reactant of the next
# - `LiquidCSTR_Isothermal_Dynamic` run as a closed batch, by setting every flow to zero
# - `LiquidBulkLog` to collect a time series without hand rolling the bookkeeping
# - discrete events (taking a coffee) injected between integration steps
#
# **What it is not.** The rate constants below are illustrative, chosen to give textbook
# half-lives, not fitted to measurements. Real caffeine clearance varies several fold
# between people with CYP1A2 genotype, smoking, pregnancy and oral contraceptives. Read
# this as how a chain of first order reactions behaves, not as what happens to you.

# %%
import datetime

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

from testlablib import testlablib as lab

# %% [markdown]
# ## 1. The blood
#
# Subclassing `LiquidStream` is the normal way to define a feed you intend to reuse: the
# species, the property functions and the reactions are declared once in `__init__`, and
# the subclass takes arguments that suit the application rather than raw mass fractions.
#
# The four reactions are a chain. Note that each one names the previous one's product as
# its reactant, and that the last removes its reactant without producing anything - that
# is how you write an outflow from a closed system.
#
# Rate constants are first order on molality, and correspond to these half-lives:
#
# | step | enzyme | half-life |
# |---|---|---|
# | caffeine to paraxanthine | CYP1A2 | 5 h |
# | paraxanthine to 1-methylxanthine | CYP1A2, partly CYP2A6 | 7 h |
# | 1-methylxanthine to 1-methyluric acid | xanthine oxidase | 3 h |
# | 1-methyluric acid out | renal, no enzyme | 10 h |

# %%
class BloodStream(lab.LiquidStream):

    def __init__(self, temp_C, flow_kg_h):

        super().__init__(solvent_id="H2O")

        self.add_specie(id="H2O", molar_mass_kg_kmol=18, charge=0)
        self.add_specie(id="Caffeine", molar_mass_kg_kmol=194.19, charge=0)
        self.add_specie(id="Paraxanthine", molar_mass_kg_kmol=180.16, charge=0)
        self.add_specie(id="1-Methylxanthine", molar_mass_kg_kmol=166.14, charge=0)
        self.add_specie(id="1-Methyluric Acid", molar_mass_kg_kmol=182.14, charge=0)

        self.load_heat_capacity_kJ_kgK(function=self.__heat_capacity_kJ_kgK__)
        self.load_density_kg_m3(function=self.__density_kg_m3__)
        self.load_activity_coefficient(function=self.__activity_coefficient__)

        self.add_rxn_reversible(id="Caffeine -> Paraxanthine",
                                stoch={"Caffeine": -1, "Paraxanthine": 1},
                                rate_kmol_m3s=self.__rate_caffeine__,
                                dependencies=["Caffeine"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="Paraxanthine -> 1-Methylxanthine",
                                stoch={"Paraxanthine": -1, "1-Methylxanthine": 1},
                                rate_kmol_m3s=self.__rate_paraxanthine__,
                                dependencies=["Paraxanthine"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="1-Methylxanthine -> 1-Methyluric Acid",
                                stoch={"1-Methylxanthine": -1, "1-Methyluric Acid": 1},
                                rate_kmol_m3s=self.__rate_1_methylxanthine__,
                                dependencies=["1-Methylxanthine"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="1-Methyluric Acid -> Excreted",
                                stoch={"1-Methyluric Acid": -1},
                                rate_kmol_m3s=self.__rate_1_methyluric_acid__,
                                dependencies=["1-Methyluric Acid"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.set_solution_temp_K(value=temp_C + 273.15)
        self.set_solution_flow_kg_h(value=flow_kg_h)

        # Start clean: no caffeine and no metabolites anywhere in the body.
        shape = np.ones(shape=(len(temp_C),))
        self.set_specie_mass_fraction(id="H2O", value=shape)
        for id in ["Caffeine", "Paraxanthine", "1-Methylxanthine", "1-Methyluric Acid"]:
            self.set_specie_mass_fraction(id=id, value=0 * shape)
        self.normalize_mass_fractions()

    # -- properties ----------------------------------------------------------------------

    def __heat_capacity_kJ_kgK__(self, LiquidStream):
        return 4.2 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __density_kg_m3__(self, LiquidStream):
        return 1060 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __activity_coefficient__(self, LiquidStream, id):
        # Debye-Huckel. Every specie here is neutral, so z = 0 and this returns exactly 1 -
        # it is left in to show where the correction goes once you add ions.
        I = LiquidStream.get_solution_ionic_strength_mol_kg()
        z = LiquidStream.get_specie_charge(id)
        return 10 ** (- 0.51 * z ** 2 * np.sqrt(I) / (1 + 1.5 * np.sqrt(I)))

    def __zero__(self, LiquidStream):
        return 0 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    # -- rate laws -----------------------------------------------------------------------
    # Each returns (forward, backward). These are irreversible, so backward is zero - the
    # body does not reassemble caffeine from paraxanthine.

    def __first_order__(self, LiquidStream, id, k):
        r_forward = k * LiquidStream.get_specie_molality_mol_kg(id=id)
        return r_forward, 0 * r_forward

    def __rate_caffeine__(self, LiquidStream):
        return self.__first_order__(LiquidStream, "Caffeine", 3.85 * 10**(-5))

    def __rate_paraxanthine__(self, LiquidStream):
        return self.__first_order__(LiquidStream, "Paraxanthine", 2.75 * 10**(-5))

    def __rate_1_methylxanthine__(self, LiquidStream):
        return self.__first_order__(LiquidStream, "1-Methylxanthine", 6.42 * 10**(-5))

    def __rate_1_methyluric_acid__(self, LiquidStream):
        return self.__first_order__(LiquidStream, "1-Methyluric Acid", 1.93 * 10**(-5))


# %% [markdown]
# ## 2. The body as a batch reactor
#
# `LiquidCSTR_Isothermal_Dynamic` is a stirred tank with an inlet and an outlet. Set both
# flows to zero and it becomes a closed batch: nothing enters or leaves except through the
# reactions. The 5.8 kg of blood is the tank contents.
#
# `LiquidStream_to_LiquidBulk` is the conversion from a *flowing* stream to a *quantity*
# sitting somewhere. A stream has kg/h; a bulk has kg.
#
# The equilibrium call before it looks redundant when there are no instantaneous
# reactions, and here it is - but it costs nothing and it is the habit to keep, because a
# stream handed to a dynamic reactor should always start on its own equilibrium manifold.

# %%
SUBJECT_BLOOD_KG = 5.8
BODY_TEMP_C = 37.0
COFFEE_CAFFEINE_KG = 0.000095            # 95 mg, about one strong cup
COFFEE_HOURS = [8, 9, 12]                # when the coffees are taken, local time

samples = np.ones(shape=(1,))

blood_stream = BloodStream(temp_C=BODY_TEMP_C * samples, flow_kg_h=0.0 * samples)
blood_stream = lab.LiquidEquilibrium_Isothermal().react(blood_stream, lr=0.25)
blood_bulk = lab.LiquidStream_to_LiquidBulk(blood_stream, quantity_kg=SUBJECT_BLOOD_KG * samples)

body = lab.LiquidCSTR_Isothermal_Dynamic()

# %% [markdown]
# ## 3. Nineteen days of the same routine
#
# Long enough that the opening transient has washed out and each day repeats the one
# before. That matters: the interesting result is not the first cup, it is what the
# metabolites do once the routine is established.
#
# A coffee is a discrete event, so it is applied *between* integration steps rather than
# as a reaction - add the caffeine to the tank, renormalise, and integrate on. Any dosing,
# injection or charge to a vessel is handled the same way.

# %%
start = datetime.datetime(year=2027, month=1, day=1, hour=6)
stop = datetime.datetime(year=2027, month=1, day=20, hour=6)
delta = datetime.timedelta(minutes=10)

log = lab.LiquidBulkLog(blood_bulk)
time_log = [start]
now = start

while now < stop:

    if now.hour in COFFEE_HOURS and now.minute == 0:
        dose = COFFEE_CAFFEINE_KG / SUBJECT_BLOOD_KG
        blood_bulk.set_specie_mass_fraction(
            id="Caffeine", value=blood_bulk.get_specie_mass_fraction("Caffeine") + dose)
        blood_bulk.normalize_mass_fractions()

    blood_bulk, _ = body.react(LiquidBulkInit=blood_bulk,
                               LiquidStreamIn=blood_stream,
                               flow_out_kg_h=blood_stream.flow_kg_h,
                               step_size_tot_s=delta.total_seconds(),
                               step_size_s=delta.total_seconds(),
                               lr=0.25)

    log.append(blood_bulk)
    now = now + delta
    time_log.append(now)

# %% [markdown]
# ## 4. The last day
#
# Plotted in micromol/kg, which keeps the numbers readable - one cup is about 84 umol/kg
# spread through the blood.
#
# Two things to look for. The metabolites peak after the parent compound and decay more
# slowly, which is what a sequential chain always does. And 1-methyluric acid, with the
# longest half-life of the four, never returns to zero overnight - it accumulates to a
# baseline that the next morning starts from.

# %%
SPECIES = ["Caffeine", "Paraxanthine", "1-Methylxanthine", "1-Methyluric Acid"]
last_day = slice(-145, None)

plt.figure(figsize=(10, 5))

for id in SPECIES:
    plt.plot(time_log[last_day],
             10**6 * log.LiquidBulk.get_specie_molality_mol_kg(id=id)[last_day, 0],
             label=id)

plt.axvspan(stop - datetime.timedelta(hours=8), stop, color="navy", alpha=0.2, zorder=0)
# y in axes fraction, x in data coordinates, so the label sits inside the shading
# whatever the y limits turn out to be.
plt.text(stop - datetime.timedelta(hours=4), 0.94, "asleep",
         transform=plt.gca().get_xaxis_transform(),
         ha="center", va="top", color="navy", fontsize=8)

plt.gca().xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
plt.xlabel("Time of day")
plt.ylabel("Molality [umol/kg]")
plt.title("Caffeine and metabolites, day 19 of coffee at 08:00, 09:00 and 12:00")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()
