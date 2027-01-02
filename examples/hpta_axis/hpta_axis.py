import datetime
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from testlablib import testlablib as lab





class BloodStream(lab.LiquidStream):

    def __init__(self, temp_C, flow_kg_h):

        super().__init__(solvent_id="H2O")

        self.add_specie(id="H2O", molar_mass_kg_kmol=18, charge=0)
        self.add_specie(id="GnRH", molar_mass_kg_kmol=1182, charge=0)
        self.add_specie(id="LH", molar_mass_kg_kmol=30000, charge=0)
        self.add_specie(id="T", molar_mass_kg_kmol=288.42, charge=0)
        self.add_specie(id="E2", molar_mass_kg_kmol=272.38, charge=0)
        self.add_specie(id="AR", molar_mass_kg_kmol=99000, charge=0)
        self.add_specie(id="T-AR", molar_mass_kg_kmol=99000 + 288.42, charge=0)
        self.add_specie(id="ER", molar_mass_kg_kmol=66000, charge=0)
        self.add_specie(id="E2-ER", molar_mass_kg_kmol=66000 + 272.38, charge=0)
        self.add_specie(id="SHBG", molar_mass_kg_kmol=95000, charge=0)
        self.add_specie(id="T-SHBG", molar_mass_kg_kmol=95000 + 288.42, charge=0)
        self.add_specie(id="E2-SHBG", molar_mass_kg_kmol=95000 + 272.38, charge=0)
        self.add_specie(id="Albumin", molar_mass_kg_kmol=66500, charge=0)
        self.add_specie(id="T-Alb", molar_mass_kg_kmol=66500 + 288.42, charge=0)
        self.add_specie(id="E2-Alb", molar_mass_kg_kmol=66500 + 272.38, charge=0)

        self.load_heat_capacity_kJ_kgK(function=self.__heat_capacity_kJ_kgK__)
        self.load_density_kg_m3(function=self.__density_kg_m3__)
        self.load_activity_coefficient(function=self.__activity_coefficient__)

        self.add_rxn_insta(id="T + AR = T-AR",
                           stoch={"T": -1, "AR": -1, "T-AR": 1},
                           unit={"T": "c", "AR": "c", "T-AR": "c"},
                           equilibrium_constant=self.__K_T_AR__)

        self.add_rxn_insta(id="E2 + ER = E2-ER",
                           stoch={"E2": -1, "ER": -1, "E2-ER": 1},
                           unit={"E2": "c", "ER": "c", "E2-ER": "c"},
                           equilibrium_constant=self.__K_E2_ER__)

        self.add_rxn_insta(id="T + SHBG = T-SHBG",
                           stoch={"T": -1, "SHBG": -1, "T-SHBG": 1},
                           unit={"T": "c", "SHBG": "c", "T-SHBG": "c"},
                           equilibrium_constant=self.__K_T_SHBG__)

        self.add_rxn_insta(id="E2 + SHBG = E2-SHBG",
                           stoch={"E2": -1, "SHBG": -1, "E2-SHBG": 1},
                           unit={"E2": "c", "SHBG": "c", "E2-SHBG": "c"},
                           equilibrium_constant=self.__K_E2_SHBG__)

        self.add_rxn_insta(id="T + Alb = T-Alb",
                           stoch={"T": -1, "Albumin": -1, "T-Alb": 1},
                           unit={"T": "c", "Albumin": "c", "T-Alb": "c"},
                           equilibrium_constant=self.__K_T_Alb__)

        self.add_rxn_insta(id="E2 + Alb = E2-Alb",
                           stoch={"E2": -1, "Albumin": -1, "E2-Alb": 1},
                           unit={"E2": "c", "Albumin": "c", "E2-Alb": "c"},
                           equilibrium_constant=self.__K_E2_Alb__)

        self.add_rxn_reversible(id="GnRH Generation",
                                stoch={"GnRH": 1},
                                rate_kmol_m3s=self.__rate_GnRH_generation__,
                                dependencies=["AR", "ER"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="GnRH Clearance",
                                stoch={"GnRH": -1},
                                rate_kmol_m3s=self.__rate_GnRH_clearance__,
                                dependencies=["GnRH"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="LH Generation",
                                stoch={"LH": 1},
                                rate_kmol_m3s=self.__rate_LH_generation__,
                                dependencies=["GnRH"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="LH Clearance",
                                stoch={"LH": -1},
                                rate_kmol_m3s=self.__rate_LH_clearance__,
                                dependencies=["LH"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="Testosterone Generation",
                                stoch={"T": 1},
                                rate_kmol_m3s=self.__rate_testosterone_generation__,
                                dependencies=["LH"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="Testosterone -> Estradiol",
                                stoch={"T": -1, "E2": 1},
                                rate_kmol_m3s=self.__rate_aromatase__,
                                dependencies=["T", "T-Alb"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="Testosterone Clearance",
                                stoch={"T": -1},
                                rate_kmol_m3s=self.__rate_testosterone_clearance__,
                                dependencies=["Testosterone", "T-Alb"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.add_rxn_reversible(id="Estradiol Clearance",
                                stoch={"E2": -1},
                                rate_kmol_m3s=self.__rate_estradiol_clearance__,
                                dependencies=["E2", "E2-Alb"],
                                exothermic_heat_kJ_kmol=self.__zero__)

        self.set_solution_temp_K(value=temp_C + 273.15)
        self.set_solution_flow_kg_h(value=flow_kg_h)

        shape = np.ones(shape=(len(temp_C),))
        z = np.zeros(shape=(len(temp_C),))
        rho = 1060.0

        self.add_info(key="time_of_day_h", value=0.0 * shape)

        self.set_specie_mass_fraction(id="H2O", value=shape)
        self.set_specie_mass_fraction(id="GnRH", value=4.8 * 10**(-12) * shape)
        self.set_specie_mass_fraction(id="LH", value=1.9 * 10**(-10) * shape)
        self.set_specie_mass_fraction(id="T", value=5.5 * 10**(-9) * shape)
        self.set_specie_mass_fraction(id="E2", value=2.6 * 10**(-11) * shape)
        self.set_specie_mass_fraction(id="AR", value=1.0 * 10 ** (-10) * 99000 / rho * shape)
        self.set_specie_mass_fraction(id="T-AR", value=z)
        self.set_specie_mass_fraction(id="ER", value=1.0 * 10 ** (-12)  * 66000 / rho * shape)
        self.set_specie_mass_fraction(id="E2-ER", value=z)
        self.set_specie_mass_fraction(id="SHBG", value=36.89 * 10 ** (-9) * 95000 / rho * shape)
        self.set_specie_mass_fraction(id="T-SHBG", value=z)
        self.set_specie_mass_fraction(id="E2-SHBG", value=z)
        self.set_specie_mass_fraction(id="Albumin", value=6.466 * 10 ** (-4)  * 66500 / rho * shape)
        self.set_specie_mass_fraction(id="T-Alb", value=z)
        self.set_specie_mass_fraction(id="E2-Alb", value=z)
        self.normalize_mass_fractions()

    def __heat_capacity_kJ_kgK__(self, LiquidStream):
        return 4.2 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __density_kg_m3__(self, LiquidStream):
        return 1060 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __activity_coefficient__(self, LiquidStream, id):
        return np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __zero__(self, LiquidStream):
        return 0 * np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __ones__(self, LiquidStream):
        return np.ones(shape=LiquidStream.get_solution_temp_K().shape)

    def __K_T_AR__(self, LiquidStream):
        return 1.0 * 10 ** (9) * self.__ones__(LiquidStream)

    def __K_E2_ER__(self, LiquidStream):
        return 5.0 * 10 ** (11)  * self.__ones__(LiquidStream)

    def __K_T_SHBG__(self, LiquidStream):
        return 1.00 * 10 ** (9) * self.__ones__(LiquidStream)

    def __K_E2_SHBG__(self, LiquidStream):
        return 3.14 * 10 ** (8) * self.__ones__(LiquidStream)

    def __K_T_Alb__(self, LiquidStream):
        return 3.60 * 10 ** (4)  * self.__ones__(LiquidStream)

    def __K_E2_Alb__(self, LiquidStream):
        return 4.21 * 10 ** (4) * self.__ones__(LiquidStream)

    def __bioavailable_T__(self, LiquidStream):
        return LiquidStream.get_specie_molarity_kmol_m3(id="T") + LiquidStream.get_specie_molarity_kmol_m3(id="T-Alb")

    def __bioavailable_E2__(self, LiquidStream):
        return LiquidStream.get_specie_molarity_kmol_m3(id="E2") + LiquidStream.get_specie_molarity_kmol_m3(id="E2-Alb")

    def __rate_GnRH_generation__(self, LiquidStream):

        AR_free = LiquidStream.get_specie_molarity_kmol_m3(id="AR")
        ER_free = LiquidStream.get_specie_molarity_kmol_m3(id="ER")

        AR_TOTAL = LiquidStream.get_specie_molarity_kmol_m3(id="AR") + LiquidStream.get_specie_molarity_kmol_m3(id="T-AR")
        ER_TOTAL = LiquidStream.get_specie_molarity_kmol_m3(id="ER") + LiquidStream.get_specie_molarity_kmol_m3(id="E2-ER")

        hour = LiquidStream.get_info(id="time_of_day_h")
        circadian = 1.0 + 0.40 * np.cos(2 * np.pi * (hour - 2.0) / 24.0)
        r_forward = 1.82 * 10 ** (-13) * circadian * (AR_free / AR_TOTAL) * (ER_free / ER_TOTAL)
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_GnRH_clearance__(self, LiquidStream):
        k_forward = np.log(2) / (5 * 60)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="GnRH")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_LH_generation__(self, LiquidStream):
        k_forward = 0.5 * 10**(-3)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="GnRH")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_LH_clearance__(self, LiquidStream):
        k_forward = np.log(2) / (25 * 60)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="LH")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_testosterone_generation__(self, LiquidStream):
        k_forward = 2.45 * 10**(-2)
        r_forward = k_forward * LiquidStream.get_specie_molarity_kmol_m3(id="LH")
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_aromatase__(self, LiquidStream):
        k_forward = 9.05 * 10**(-8)
        r_forward = k_forward * self.__bioavailable_T__(LiquidStream)
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_testosterone_clearance__(self, LiquidStream):
        k_forward = np.log(2) / (4 * 3600)
        r_forward = k_forward * self.__bioavailable_T__(LiquidStream)
        r_backward = 0 * r_forward
        return r_forward, r_backward

    def __rate_estradiol_clearance__(self, LiquidStream):
        k_forward = np.log(2) / (13 * 3600)
        r_forward = k_forward * self.__bioavailable_E2__(LiquidStream)
        r_backward = 0 * r_forward
        return r_forward, r_backward




shape = np.ones(shape=(1,))

blood_stream = BloodStream(temp_C=37.0 * shape, flow_kg_h=0.0 * shape)
blood_stream = lab.LiquidEquilibrium_Isothermal().react(blood_stream, lr=0.25)
blood_bulk = lab.LiquidStream_to_LiquidBulk(blood_stream, quantity_kg=5.8 * shape)

body = lab.LiquidCSTR_Isothermal_Dynamic()

start = datetime.datetime(year=2027, month=1, day=1, hour=6)
stop = datetime.datetime(year=2027, month=1, day=9, hour=6)
delta = datetime.timedelta(minutes=10)

log = lab.LiquidBulkLog(blood_bulk)
time_log = [start]
now = start

while now < stop:

    hours = now.hour + now.minute / 60 + now.second / 3600
    blood_bulk.add_info(key="time_of_day_h", value=hours * np.ones(shape=blood_bulk.temp_K.shape))

    blood_bulk, _ = body.react(LiquidBulkInit=blood_bulk,
                               LiquidStreamIn=blood_stream,
                               flow_out_kg_h=blood_stream.flow_kg_h,
                               step_size_tot_s=delta.total_seconds(),
                               step_size_s=delta.total_seconds(),
                               lr=0.25)

    log.append(blood_bulk)
    now = now + delta
    time_log.append(now)


T_free = log.LiquidBulk.get_specie_molarity_kmol_m3(id="T")[:, 0]
T_shbg = log.LiquidBulk.get_specie_molarity_kmol_m3(id="T-SHBG")[:, 0]
T_alb = log.LiquidBulk.get_specie_molarity_kmol_m3(id="T-Alb")[:, 0]
T_ar = log.LiquidBulk.get_specie_molarity_kmol_m3(id="T-AR")[:, 0]

E_free = log.LiquidBulk.get_specie_molarity_kmol_m3(id="E2")[:, 0]
E_shbg = log.LiquidBulk.get_specie_molarity_kmol_m3(id="E2-SHBG")[:, 0]
E_alb = log.LiquidBulk.get_specie_molarity_kmol_m3(id="E2-Alb")[:, 0]
E_er =  log.LiquidBulk.get_specie_molarity_kmol_m3(id="E2-ER")[:, 0]

T_total = T_free + T_shbg + T_alb + T_ar
E_total = E_free + E_shbg + E_alb + E_er

GnRH_pmol_l = 10**12 * log.LiquidBulk.get_specie_molarity_kmol_m3(id="GnRH")[:, 0]
LH_IU_l= log.LiquidBulk.get_specie_molarity_kmol_m3(id="LH")[:, 0] * 30000 / (1.66 * 10**(-7))
T_ng_dl = 10**8 * 288.42 * T_total
E_pmol_l = 10**12 * E_total


fig = plt.figure(1, figsize=(11, 8))
graph1 = plt.subplot(4, 1, 1)
graph2 = plt.subplot(4, 1, 2, sharex=graph1)
graph3 = plt.subplot(4, 1, 3, sharex=graph1)
graph4 = plt.subplot(4, 1, 4, sharex=graph1)

graph1.plot(time_log, GnRH_pmol_l)
graph1.set_ylabel("GnRH\n[pmol/l]")
graph1.grid(True)
graph1.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
graph1.tick_params(labelbottom=False)

graph2.axhspan(3, 6, color="green", alpha=0.2, zorder=0)
graph2.plot(time_log, LH_IU_l)
graph2.set_ylabel("LH\n[IU/l]")
graph2.set_ylim([0, 10])
graph2.grid(True)
graph2.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
graph2.tick_params(labelbottom=False)

graph3.axhspan(300, 1000, color="green", alpha=0.2, zorder=0)
graph3.plot(time_log, T_ng_dl, label="total")
graph3.set_ylabel("Testosterone\n[ng/dl]")
graph3.set_ylim([0, 1200])
graph3.legend(loc="lower right", fontsize=8)
graph3.grid(True)
graph3.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
graph3.tick_params(labelbottom=False)

graph4.axhspan(40, 160, color="green", alpha=0.2, zorder=0)
graph4.plot(time_log, E_pmol_l, label="total")
graph4.set_ylabel("Estradiol\n[pmol/l]")
graph4.set_ylim([0, 200])
graph4.legend(loc="lower right", fontsize=8)
graph4.grid(True)
graph4.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
graph4.tick_params(labelbottom=True)

graph4.set_xlabel("Datetime")

plt.show()
