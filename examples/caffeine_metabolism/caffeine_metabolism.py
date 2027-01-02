import datetime
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from testlablib import testlablib as lab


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
        shape = np.ones(shape=(len(temp_C),))
        self.set_specie_mass_fraction(id="H2O", value=shape)
        for id in ["Caffeine", "Paraxanthine", "1-Methylxanthine", "1-Methyluric Acid"]:
            self.set_specie_mass_fraction(id=id, value=0 * shape)
        self.normalize_mass_fractions()

    def __heat_capacity_kJ_kgK__(self, LiquidStream):
        return 4.2 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __density_kg_m3__(self, LiquidStream):
        return 1060 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __activity_coefficient__(self, LiquidStream, id):
        return np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __zero__(self, LiquidStream):
        return 0 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __rate_caffeine__(self, LiquidStream):
        k_forward = np.log(2) / (5 * 3600)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="Caffeine")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_paraxanthine__(self, LiquidStream):
        k_forward = np.log(2) / (7 * 3600)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="Paraxanthine")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_1_methylxanthine__(self, LiquidStream):
        k_forward = np.log(2) / (3 * 3600)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="1-Methylxanthine")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_1_methyluric_acid__(self, LiquidStream):
        k_forward = np.log(2) / (10 * 3600)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="1-Methyluric Acid")
        r_backward = 0 * r_forward
        return r_forward, r_backward


SUBJECT_BLOOD_KG = 5.8
BODY_TEMP_C = 37.0
COFFEE_CAFFEINE_KG = 0.000095            # 95 mg, about one strong cup
COFFEE_HOURS = [8, 9, 12]

samples = np.ones(shape=(1,))

blood_stream = BloodStream(temp_C=BODY_TEMP_C * samples, flow_kg_h=0.0 * samples)
blood_stream = lab.LiquidEquilibrium_Isothermal().react(blood_stream, lr=0.25)
blood_bulk = lab.LiquidStream_to_LiquidBulk(blood_stream, quantity_kg=SUBJECT_BLOOD_KG * samples)
body = lab.LiquidCSTR_Isothermal_Dynamic()

start = datetime.datetime(year=2027, month=1, day=1, hour=6)
stop = datetime.datetime(year=2027, month=1, day=20, hour=6)
delta = datetime.timedelta(minutes=10)

log = lab.LiquidBulkLog(blood_bulk)
time_log = [start]
now = start

while now < stop:

    if now.hour in COFFEE_HOURS and now.minute == 0:
        dose = COFFEE_CAFFEINE_KG / SUBJECT_BLOOD_KG
        blood_bulk.set_specie_mass_fraction(id="Caffeine", value=blood_bulk.get_specie_mass_fraction("Caffeine") + dose)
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


plt.figure(1, figsize=(10, 5))
for id in log.LiquidBulk.specie.keys():
    if id != "H2O":
        plt.plot(time_log, 10**6 * log.LiquidBulk.get_specie_molality_mol_kg(id=id), label=id)

plt.gca().xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
plt.xlabel("Datetime")
plt.ylabel("Molality [umol/kg]")
plt.legend()
plt.grid(True)
plt.tight_layout()

plt.figure(2, figsize=(10, 5))
last_day = slice(-145, None)             # 24 h at 10 minute steps
for id in log.LiquidBulk.specie.keys():
    if id != "H2O":
        plt.plot(time_log[last_day], 10**6 * log.LiquidBulk.get_specie_molality_mol_kg(id=id)[last_day, 0], label=id)

plt.axvspan(stop - datetime.timedelta(hours=8), stop, color="navy", alpha=0.2, zorder=0)
plt.text(stop - datetime.timedelta(hours=4), 0.94, "asleep", transform=plt.gca().get_xaxis_transform(), ha="center", va="top", color="navy", fontsize=8)
plt.gca().xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
plt.xlabel("Datetime")
plt.ylabel("Molality [umol/kg]")
plt.title("Day 19")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()


