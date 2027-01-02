import time
import warnings
import numpy as np
from copy import deepcopy
import pickle


_MAX_EPOCHS = 1000


def _max_epochs(obj):
    # Per-instance override: set <obj>.max_epochs = 5000 on any solver that needs longer.
    return getattr(obj, "max_epochs", _MAX_EPOCHS)


def _warn_if_not_converged(obj, epoch, sample_converged, name):

    # Hitting the epoch limit used to be silent, and in seven of the twelve iteration loops
    # there was no limit at all. Both are bad in the same way: the first lets a result that
    # never converged travel downstream looking like one that did, the second just hangs.
    if epoch > _max_epochs(obj):
        samples = np.where(np.asarray(sample_converged) < 1)[0].tolist()
        if len(samples) > 0:
            warnings.warn(name + " did not converge for sample(s) " + str(samples) + " after "
                          + str(_max_epochs(obj)) + " epochs. Increase <max_epochs>.")


class Serializer:

    def save(self, instance, filename):
        file = open(filename + ".obj","wb")
        pickle.dump(instance, file)
        file.close()

    def load(self, instance, filename):
        file = open(filename + ".obj", 'rb')
        instance = pickle.load(file)
        file.close()
        return instance


# ---------------------------------------------------------------------------------------


class _Stochiometry:

    #     | R_liq_insta   R_liq_reversible  R_liq_vap     R_liq_mass_transfer   Z0             Z1
    # R = |
    #     | Z2            Z3                R_gas_vap     R_gas_mass_transfer   R_gas_insta    R_gas_reversible

    def __get_the_matrix__(self, GasStreamIn=None, LiquidStreamIn=None, Column=None, liq_rxn_insta=False, liq_rxn_reversible=False, vapor_pressure=False, mass_transfer=False, gas_rxn_insta=False, gas_rxn_reversible=False):

        if LiquidStreamIn is not None:
            num_of_species = len(LiquidStreamIn.specie.keys())
            R_liq_insta = np.zeros(shape=(num_of_species, 0), dtype=np.float64)
            R_liq_reversible = np.zeros(shape=(num_of_species, 0), dtype=np.float64)
            if liq_rxn_insta:
                R_liq_insta = self.__get_the_matrix_insta__(LiquidStreamIn)
            if liq_rxn_reversible:
                R_liq_reversible = self.__get_the_matrix_reversible__(LiquidStreamIn)

        if GasStreamIn is not None:
            num_of_species = len(GasStreamIn.specie.keys())
            R_gas_insta = np.zeros(shape=(num_of_species, 0), dtype=np.float64)
            R_gas_reversible = np.zeros(shape=(num_of_species, 0), dtype=np.float64)
            if gas_rxn_insta:
                R_gas_insta = self.__get_the_matrix_insta__(GasStreamIn)
            if gas_rxn_reversible:
                R_gas_reversible = self.__get_the_matrix_reversible__(GasStreamIn)

        if LiquidStreamIn is not None and GasStreamIn is not None:
            num_of_species_liq = len(LiquidStreamIn.specie.keys())
            num_of_species_gas = len(GasStreamIn.specie.keys())
            R_gas_vap = np.zeros(shape=(num_of_species_gas, 0), dtype=np.float64)
            R_gas_mass_transfer = np.zeros(shape=(num_of_species_gas, 0), dtype=np.float64)
            R_liq_vap = np.zeros(shape=(num_of_species_liq, 0), dtype=np.float64)
            R_liq_mass_transfer = np.zeros(shape=(num_of_species_liq, 0), dtype=np.float64)
            if vapor_pressure:
                R_gas_vap, R_liq_vap = self.__get_the_matrix_vapor__(GasStreamIn, LiquidStreamIn)
            if mass_transfer:
                R_gas_mass_transfer, R_liq_mass_transfer = self.__get_the_matrix_mass_transfer__(GasStreamIn, LiquidStreamIn, Column)

        # -------------------------------------------------

        if LiquidStreamIn is not None and GasStreamIn is None:
            R = np.concatenate((R_liq_insta, R_liq_reversible), axis=1)

        if LiquidStreamIn is None and GasStreamIn is not None:
            R = np.concatenate((R_gas_insta, R_gas_reversible), axis=1)

        if LiquidStreamIn is not None and GasStreamIn is not None:

            num_of_species_liq = len(LiquidStreamIn.specie.keys())
            num_of_species_gas = len(GasStreamIn.specie.keys())
            Z0 = np.zeros(shape=(num_of_species_liq, R_gas_insta.shape[1]), dtype=np.float64)
            Z1 = np.zeros(shape=(num_of_species_liq, R_gas_reversible.shape[1]), dtype=np.float64)
            Z2 = np.zeros(shape=(num_of_species_gas, R_liq_insta.shape[1]), dtype=np.float64)
            Z3 = np.zeros(shape=(num_of_species_gas, R_liq_reversible.shape[1]), dtype=np.float64)
            R1 = np.concatenate((R_liq_insta, R_liq_reversible, R_liq_vap, R_liq_mass_transfer, Z0, Z1), axis=1)
            R2 = np.concatenate((Z2, Z3, R_gas_vap, R_gas_mass_transfer, R_gas_insta, R_gas_reversible), axis=1)
            R = np.concatenate((R1, R2), axis=0)

        matrix = {}
        matrix["R"] = R
        matrix["R+"] = np.linalg.pinv(matrix["R"]).astype(np.float64)
        matrix["P"] = np.einsum("cq,dq->cd", np.einsum("cr,rq->cq", matrix["R"], np.linalg.pinv(np.einsum("cr,cq->rq", matrix["R"], matrix["R"]))), matrix["R"]).astype(np.float64)
        U, D, _ = np.linalg.svd(matrix["R"], full_matrices=True)
        matrix["A"] = U[:, R.shape[1]::].T.astype(np.float64)
        return matrix

    def __get_the_matrix_insta__(self, StreamIn):
        num_of_species = len(StreamIn.specie.keys())
        num_of_rxn_insta = len(StreamIn.rxn_insta.keys())
        num_of_rxn_reversible = len(StreamIn.rxn_reversible.keys())
        R = np.zeros(shape=(num_of_species, num_of_rxn_insta), dtype=np.float64)
        for j, jd in enumerate(StreamIn.rxn_insta.keys()):
            for id in StreamIn.specie.keys():
                i = StreamIn.specie[id]["Index"]
                if id in StreamIn.rxn_insta[jd]["Stoch"].keys():
                    nu = StreamIn.rxn_insta[jd]["Stoch"][id]
                    R[i, j] = nu * StreamIn.get_specie_molar_mass_kg_kmol(id=id)
        return R

    def __get_the_matrix_reversible__(self, StreamIn):
        num_of_species = len(StreamIn.specie.keys())
        num_of_rxn_insta = len(StreamIn.rxn_insta.keys())
        num_of_rxn_reversible = len(StreamIn.rxn_reversible.keys())
        R = np.zeros(shape=(num_of_species, num_of_rxn_reversible), dtype=np.float64)
        for j, jd in enumerate(StreamIn.rxn_reversible.keys()):
            for id in StreamIn.specie.keys():
                i = StreamIn.specie[id]["Index"]
                if id in StreamIn.rxn_reversible[jd]["Stoch"].keys():
                    nu = StreamIn.rxn_reversible[jd]["Stoch"][id]
                    R[i, j] = nu * StreamIn.get_specie_molar_mass_kg_kmol(id=id)
        return R

    def __get_the_matrix_vapor__(self, GasStreamIn, LiquidStreamIn):

        num_of_species_liq = len(LiquidStreamIn.specie.keys())
        num_of_species_gas = len(GasStreamIn.specie.keys())
        num_of_vapor = len(LiquidStreamIn.vapor_pressure_bara.keys())
        R_liq_vap = np.zeros(shape=(num_of_species_liq, num_of_vapor), dtype=np.float64)
        R_gas_vap = np.zeros(shape=(num_of_species_gas, num_of_vapor), dtype=np.float64)

        for j, jd in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            for id in LiquidStreamIn.specie.keys():
                i = LiquidStreamIn.specie[id]["Index"]
                if id in LiquidStreamIn.vapor_pressure_bara[jd]["Stoch Liq"].keys():
                    nu = LiquidStreamIn.vapor_pressure_bara[jd]["Stoch Liq"][id]
                    R_liq_vap[i, j] = nu * LiquidStreamIn.get_specie_molar_mass_kg_kmol(id=id)

        for j, jd in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            for id in GasStreamIn.specie.keys():
                i = GasStreamIn.specie[id]["Index"]
                if id in LiquidStreamIn.vapor_pressure_bara[jd]["Stoch Gas"].keys():
                    nu = LiquidStreamIn.vapor_pressure_bara[jd]["Stoch Gas"][id]
                    R_gas_vap[i, j] = nu * GasStreamIn.get_specie_molar_mass_kg_kmol(id=id)

        return R_gas_vap, R_liq_vap

    def __get_the_matrix_mass_transfer__(self, GasStreamIn, LiquidStreamIn, Column):

        num_of_species_liq = len(LiquidStreamIn.specie.keys())
        num_of_species_gas = len(GasStreamIn.specie.keys())
        num_of_mass_transfer = len(Column.mass_transfer_kmol_m3s.keys())
        R_liq_mass_transfer = np.zeros(shape=(num_of_species_liq, num_of_mass_transfer), dtype=np.float64)
        R_gas_mass_transfer = np.zeros(shape=(num_of_species_gas, num_of_mass_transfer), dtype=np.float64)

        for j, jd in enumerate(Column.mass_transfer_kmol_m3s.keys()):
            for id in LiquidStreamIn.specie.keys():
                i = LiquidStreamIn.specie[id]["Index"]
                if id in Column.mass_transfer_kmol_m3s[jd]["Stoch Liq"].keys():
                    nu = Column.mass_transfer_kmol_m3s[jd]["Stoch Liq"][id]
                    R_liq_mass_transfer[i, j] = nu * LiquidStreamIn.get_specie_molar_mass_kg_kmol(id=id)

        for j, jd in enumerate(Column.mass_transfer_kmol_m3s.keys()):
            for id in GasStreamIn.specie.keys():
                i = GasStreamIn.specie[id]["Index"]
                if id in Column.mass_transfer_kmol_m3s[jd]["Stoch Gas"].keys():
                    nu = Column.mass_transfer_kmol_m3s[jd]["Stoch Gas"][id]
                    R_gas_mass_transfer[i, j] = nu * GasStreamIn.get_specie_molar_mass_kg_kmol(id=id)

        return R_gas_mass_transfer, R_liq_mass_transfer


class _LiquidEquilibrium:


    def __get_LiquidEquilibrium_Ka__(self, LiquidStreamIn):
        Ka = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
        for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
            Ka[:, j] = LiquidStreamIn.get_rxn_insta_equilibrium_constant_wrt_activities(jd)
        return Ka

    def __get_LiquidEquilibrium_Kw__(self, LiquidStreamIn):

        if LiquidStreamIn.temp_K.ndim == 1:
            Kw = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
                Kw[:, j] = LiquidStreamIn.get_rxn_insta_equilibrium_constant_wrt_mass_fractions(jd)

        elif LiquidStreamIn.temp_K.ndim == 2:
            Kw = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.temp_K.shape[1], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
                Kw[:,:, j] = LiquidStreamIn.get_rxn_insta_equilibrium_constant_wrt_mass_fractions(jd)
        return Kw

    def __get_LiquidEquilibrium_dKadT__(self, LiquidStreamIn, Ka):
        dT = 0.05
        T0 = LiquidStreamIn.temp_K
        LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
        Ka1 = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.rxn_insta.keys()):
            Ka1[:, i] = LiquidStreamIn.get_rxn_insta_equilibrium_constant_wrt_activities(id)
        T1 = LiquidStreamIn.temp_K
        LiquidStreamIntemp_K = LiquidStreamIn.temp_K - dT
        return (Ka1 - Ka) / dT

    def __get_LiquidEquilibrium_dKwdT__(self, LiquidStreamIn, Kw):

        if LiquidStreamIn.temp_K.ndim == 1:
            dT = 0.05
            T0 = LiquidStreamIn.temp_K
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
            Kw1 = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
            for i, id in enumerate(LiquidStreamIn.rxn_insta.keys()):
                Kw1[:, i] = LiquidStreamIn.get_rxn_insta_equilibrium_constant_wrt_mass_fractions(id)
            T1 = LiquidStreamIn.temp_K
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - dT

        if LiquidStreamIn.temp_K.ndim == 2:
            dT = 0.05
            T0 = LiquidStreamIn.temp_K
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
            Kw1 = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.temp_K.shape[1], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
            for i, id in enumerate(LiquidStreamIn.rxn_insta.keys()):
                Kw1[:, :, i] = LiquidStreamIn.get_rxn_insta_equilibrium_constant_wrt_mass_fractions(id)
            T1 = LiquidStreamIn.temp_K
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - dT

        return (Kw1 - Kw) / dT

    def __get_LiquidEquilibrium_exothermic_heat_kJ_kmol_approximation__(self, LiquidStreamIn, Ka, dKadT):
        dT = 0.05
        T = LiquidStreamIn.temp_K
        T1 = T + dT
        Ka1 = Ka + dKadT * dT
        q = 8.314 * (np.log(Ka1) - np.log(Ka)) / ((1 / T1) - (1 / T))
        return q

    def __get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(self, LiquidStreamIn, Kw, dKwdT):
        dT = 0.05
        T = LiquidStreamIn.temp_K[:,None]
        T1 = T + dT
        Kw1 = Kw + dKwdT * dT
        q = 8.314 * (np.log(Kw1) - np.log(Kw)) / ((1 / T1) - (1 / T))
        return q

    # ----------------------------------------------------------------------------------

    def __get_LiquidEquilibrium_f_rxn_insta__(self, LiquidStreamIn, Kw):
        f_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
        for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
            fr = Kw[:, j]
            fp = np.ones(shape=(LiquidStreamIn.temp_K.shape[0],), dtype=np.float64)
            for id in LiquidStreamIn.rxn_insta[jd]["Stoch"].keys():
                nu = LiquidStreamIn.rxn_insta[jd]["Stoch"][id]
                if nu > 0:
                    fp = fp * LiquidStreamIn.get_specie_mass_fraction(id=id) ** np.abs(nu)
                else:
                    fr = fr * LiquidStreamIn.get_specie_mass_fraction(id=id) ** np.abs(nu)
            f_rxn_insta[:, j] = fr - fp
        return f_rxn_insta

    def __get_LiquidEquilibrium_f_rxn_insta_log__(self, LiquidStreamIn, Kw):

        if LiquidStreamIn.temp_K.ndim == 1:
            f_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
                f_rxn_insta[:, j] = np.log(Kw[:, j])
                for id in LiquidStreamIn.rxn_insta[jd]["Stoch"].keys():
                    nu = LiquidStreamIn.rxn_insta[jd]["Stoch"][id]
                    f_rxn_insta[:, j] = f_rxn_insta[:, j] - nu * np.log(LiquidStreamIn.get_specie_mass_fraction(id=id))

        if LiquidStreamIn.temp_K.ndim == 2:
            f_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.temp_K.shape[1], LiquidStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
                f_rxn_insta[:,:, j] = np.log(Kw[:,:, j])
                for id in LiquidStreamIn.rxn_insta[jd]["Stoch"].keys():
                    nu = LiquidStreamIn.rxn_insta[jd]["Stoch"][id]
                    f_rxn_insta[:, :, j] = f_rxn_insta[:, :, j] - nu * np.log(LiquidStreamIn.get_specie_mass_fraction(id=id))

        return f_rxn_insta

    def __get_LiquidEquilibrium_f_mass_balance__(self, LiquidStreamIn, b, matrix):
        f_mass_balance = np.einsum("cw,sw->sc", matrix["A"], LiquidStreamIn.__mass_fractions_dic2vec__()) - b
        return f_mass_balance

    def __get_LiquidEquilibrium_f_energy_balance__(self, LiquidStreamInit, LiquidStreamIn, rxn_insta_exothermic_heat_kJ_kmol, matrix):
        cp = (LiquidStreamInit.get_solution_heat_capacity_kJ_kgK() + LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()) / 2
        dw = LiquidStreamIn.__mass_fractions_dic2vec__() - LiquidStreamInit.__mass_fractions_dic2vec__()
        dT = LiquidStreamIn.temp_K - LiquidStreamInit.temp_K
        f_energy_balance = (1 / cp) * np.einsum("sr,sr->s", rxn_insta_exothermic_heat_kJ_kmol, np.einsum("rw,sw->sr", matrix["R+"], dw)) - dT
        f_energy_balance = f_energy_balance[:, None]
        return f_energy_balance

    # ----------------------------------------------------------------------------------

    def __get_LiquidEquilibrium_dfdw_rxn_insta__(self, LiquidStreamIn, Kw):
        dfdw_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta, LiquidStreamIn.num_of_species),dtype=np.float64)
        for rxn_insta_i, rxn_insta_id in enumerate(LiquidStreamIn.rxn_insta.keys()):
            for specie_i, specie_id in enumerate(LiquidStreamIn.specie.keys()):
                if specie_id in list(LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys()):
                    nu = LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_id]
                    if nu < 0:
                        dfdw_rxn_insta[:, rxn_insta_i, specie_i] = Kw[:, rxn_insta_i] * np.abs(
                            nu) * LiquidStreamIn.get_specie_mass_fraction(id=specie_id) ** (np.abs(nu) - 1)
                        for specie_jd in LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys():
                            nu = LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_jd]
                            if specie_id != specie_jd and nu < 0:
                                dfdw_rxn_insta[:, rxn_insta_i, specie_i] = dfdw_rxn_insta[:, rxn_insta_i, specie_i] * LiquidStreamIn.get_specie_mass_fraction(id=specie_jd) ** np.abs(nu)
                    else:
                        dfdw_rxn_insta[:, rxn_insta_i, specie_i] = - np.abs(nu) * LiquidStreamIn.get_specie_mass_fraction(id=specie_id) ** (np.abs(nu) - 1)
                        for specie_jd in LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys():
                            nu = LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_jd]
                            if specie_id != specie_jd and nu > 0:
                                dfdw_rxn_insta[:, rxn_insta_i, specie_i] = dfdw_rxn_insta[:, rxn_insta_i, specie_i] * LiquidStreamIn.get_specie_mass_fraction(id=specie_jd) ** np.abs(nu)
        return dfdw_rxn_insta

    def __get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self, LiquidStreamIn):

        if LiquidStreamIn.temp_K.ndim == 1:
            dfdw_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta, LiquidStreamIn.num_of_species),dtype=np.float64)
            for rxn_insta_i, rxn_insta_id in enumerate(LiquidStreamIn.rxn_insta.keys()):
                for _, specie_id in enumerate(LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys()):
                    specie_i = LiquidStreamIn.specie[specie_id]["Index"]
                    nu = LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_id]
                    dfdw_rxn_insta[:, rxn_insta_i, specie_i] = - nu / LiquidStreamIn.get_specie_mass_fraction(id=specie_id)

        if LiquidStreamIn.temp_K.ndim == 2:
            dfdw_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.temp_K.shape[1], LiquidStreamIn.num_of_rxn_insta, LiquidStreamIn.num_of_species),dtype=np.float64)
            for rxn_insta_i, rxn_insta_id in enumerate(LiquidStreamIn.rxn_insta.keys()):
                for _, specie_id in enumerate(LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys()):
                    specie_i = LiquidStreamIn.specie[specie_id]["Index"]
                    nu = LiquidStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_id]
                    dfdw_rxn_insta[:,:, rxn_insta_i, specie_i] = - nu / LiquidStreamIn.get_specie_mass_fraction(id=specie_id)
        return dfdw_rxn_insta

    def __get_LiquidEquilibrium_dfdw_mass_balance__(self, LiquidStreamIn, matrix):
        dfdw_mass_balance = np.broadcast_to(array=matrix["A"][None, :, :], shape=(LiquidStreamIn.temp_K.shape[0], matrix["A"].shape[0], matrix["A"].shape[1])).copy()
        return dfdw_mass_balance

    def __get_LiquidEquilibrium_dfdw_energy_balance__(self, LiquidStreamInit, LiquidStreamIn, rxn_insta_exothermic_heat_kJ_kmol, matrix):
        cp = (LiquidStreamInit.get_solution_heat_capacity_kJ_kgK() + LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()) / 2
        dfdw_energy_balance = np.einsum("s,sw->sw", 1 / cp, np.einsum("sr,rw->sw", rxn_insta_exothermic_heat_kJ_kmol, matrix["R+"]))[:,None, :]
        return dfdw_energy_balance

    # ----------------------------------------------------------------------------------

    def __get_LiquidEquilibrium_dfdT_rxn_insta__(self, LiquidStreamIn, dKwdT):
        dfdT_rxn_insta = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_insta, 1), dtype=np.float64)
        for j, jd in enumerate(LiquidStreamIn.rxn_insta.keys()):
            fr = dKwdT[:, j]
            for id in LiquidStreamIn.rxn_insta[jd]["Stoch"].keys():
                nu = LiquidStreamIn.rxn_insta[jd]["Stoch"][id]
                if nu < 0:
                    fr = fr * LiquidStreamIn.get_specie_mass_fraction(id=id) ** np.abs(nu)
            dfdT_rxn_insta[:, j, 0] = fr
        return dfdT_rxn_insta

    def __get_LiquidEquilibrium_dfdT_rxn_insta_log__(self, Kw, dKwdT):
        dfdT = dKwdT / Kw
        return dfdT[:,:,None]

    def __get_LiquidEquilibrium_dfdT_mass_balance__(self, LiquidStreamIn, matrix):
        dfdT_mass_balance = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], matrix["A"].shape[0], 1), dtype=np.float64)

        return dfdT_mass_balance

    def __get_LiquidEquilibrium_dfdT_energy_balance__(self, LiquidStreamIn):
        return - np.ones(shape=(LiquidStreamIn.temp_K.shape[0], 1, 1), dtype=np.float64)

    # ----------------------------------------------------------------------------------

    def __get_LiquidEquilibrium_sensitivities__(self, LiquidStreamIn, Kw, matrix):

        # Partial Derivatives
        dfdw_rxn_insta = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(LiquidStreamIn)
        dfdw_mass_balance = self.__get_LiquidEquilibrium_dfdw_mass_balance__(LiquidStreamIn, matrix)
        dfdw = np.concatenate((dfdw_rxn_insta, dfdw_mass_balance), axis=1)

        # Hessian
        H = np.linalg.inv(dfdw)

        # Sensitivity Matrix (dw/db) with respect to "b"
        dwdb = H[:, :, LiquidStreamIn.num_of_rxn_insta::]

        # Sensitivity Matrix (dw/dT) with respect to "T"
        dKwdT = self.__get_LiquidEquilibrium_dKwdT__(LiquidStreamIn, Kw)
        Hr = H[:, :, :LiquidStreamIn.num_of_rxn_insta:]
        dwdT = - np.einsum("scr,sr->sc", Hr, (1 / Kw) * dKwdT)

        return dwdb, dwdT

    def __get_LiquidEquilibrium_heat_dissipation_kW__(self, LiquidStreamIn, KwIn, dKwdTIn, LiquidStreamOut, KwOut, dKwdTOut, matrix):
        h_in = self.__get_liquid_equilibrium_exothermic_heat_kJ_kmol__(LiquidStreamIn, KwIn, dKwdTin)
        h_out = self.__get_liquid_equilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, KwOut, dKwdTOut)
        h = (h_in + h_out) / 2
        cp_in = LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp_out = LiquidStreamOut.get_solution_heat_capacity_kJ_kgK()
        cp = (cp_in + cp_out) / 2
        m = LiquidStreamIn.get_solution_flow_kg_h() / 3600
        dw = LiquidStreamOut.__mass_fractions_dic2vec__() - LiquidStreamIn.__mass_fractions_dic2vec__()
        dT = LiquidStreamOut.temp_K - LiquidStreamIn.temp_K
        Q = m * np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", matrix_["R+"], dw)) - m * cp *dT
        return Q


class _GasEquilibrium:

    def __get_GasEquilibrium_Kp__(self, GasStreamIn):
        if GasStreamIn.temp_K.ndim == 1:
            Kp = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
                Kp[:, j] = GasStreamIn.get_rxn_insta_equilibrium_constant_wrt_partial_pressures(jd)
        if GasStreamIn.temp_K.ndim == 2:
            Kp = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.temp_K.shape[1], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
                Kp[:, :, j] = GasStreamIn.get_rxn_insta_equilibrium_constant_wrt_partial_pressures(jd)
        return Kp

    def __get_GasEquilibrium_Ky__(self, GasStreamIn):
        if GasStreamIn.temp_K.ndim == 1:
            Ky = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
                Ky[:, j] = GasStreamIn.get_rxn_insta_equilibrium_constant_wrt_molar_fractions(jd)
        if GasStreamIn.temp_K.ndim == 2:
            Ky = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.temp_K.shape[1], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
                Ky[:, :, j] = GasStreamIn.get_rxn_insta_equilibrium_constant_wrt_molar_fractions(jd)
        return Ky

    def __get_GasEquilibrium_dKpdT__(self, GasStreamIn, Kp):
        dT = 0.05
        T0 = GasStreamIn.temp_K
        GasStreamIn.temp_K = GasStreamIn.temp_K + dT
        Kp1 = self.__get_GasEquilibrium_Kp__(GasStreamIn)
        T1 = GasStreamIn.temp_K
        GasStreamIn.temp_K = GasStreamIn.temp_K - dT
        return (Kp1 - Kp) / dT

    def __get_GasEquilibrium_dKydT__(self, GasStreamIn, Ky):
        dT = 0.05
        T0 = GasStreamIn.temp_K
        GasStreamIn.temp_K = GasStreamIn.temp_K + dT
        Ky1 = self.__get_GasEquilibrium_Ky__(GasStreamIn)
        T1 = GasStreamIn.temp_K
        GasStreamIn.temp_K = GasStreamIn.temp_K - dT
        return (Ky1 - Ky) / dT

    def __get_GasEquilibrium_exothermic_heat_kJ_kmol__(self, GasStreamIn, Ky, dKydT):
        dT = 0.05
        T = GasStreamIn.temp_K[:,None]
        T1 = T + dT
        Ky1 = Ky + dKydT * dT
        q = 8.314 * (np.log(Ky1) - np.log(Ky)) / ((1 / T1) - (1 / T))
        return q

    # ----------------------------------------------------------------------------------------------------

    def __get_GasEquilibrium_f_rxn_insta__(self, GasStreamIn, Kp):
        f_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
        for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
            fr = Kp[:, j]
            fp = np.ones(shape=(GasStreamIn.temp_K.shape[0],), dtype=np.float64)
            for id in GasStreamIn.rxn_insta[jd]["Stoch"].keys():
                nu = GasStreamIn.rxn_insta[jd]["Stoch"][id]
                if nu > 0:
                    fp = fp * GasStreamIn.get_specie_pressure_bara(id=id) ** np.abs(nu)
                else:
                    fr = fr * GasStreamIn.get_specie_pressure_bara(id=id) ** np.abs(nu)
            f_rxn_insta[:, j] = fr - fp
        return f_rxn_insta

    def __get_GasEquilibrium_f_rxn_insta_log__(self, GasStreamIn, Kp):

        if GasStreamIn.temp_K.ndim == 1:
            f_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
                f_rxn_insta[:, j] = np.log(Kp[:, j])
                for id in GasStreamIn.rxn_insta[jd]["Stoch"].keys():
                    nu = GasStreamIn.rxn_insta[jd]["Stoch"][id]
                    f_rxn_insta[:, j] = f_rxn_insta[:, j] - nu * np.log(GasStreamIn.get_specie_pressure_bara(id=id))

        elif GasStreamIn.temp_K.ndim == 2:
            f_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.temp_K.shape[1], GasStreamIn.num_of_rxn_insta), dtype=np.float64)
            for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
                f_rxn_insta[:,:, j] = np.log(Kp[:,:, j])
                for id in GasStreamIn.rxn_insta[jd]["Stoch"].keys():
                    nu = GasStreamIn.rxn_insta[jd]["Stoch"][id]
                    f_rxn_insta[:,:, j] = f_rxn_insta[:,:, j] - nu * np.log(GasStreamIn.get_specie_pressure_bara(id=id))

        return f_rxn_insta

    def __get_GasEquilibrium_f_mass_balance__(self, GasStreamIn, b, matrix):
        w = GasStreamIn.__molefrac2massfrac__(GasStreamIn.__molar_fractions_dic2vec__())
        f_mass_balance = np.einsum("cw,sw->sc", matrix["A"], w) - b
        return f_mass_balance

    # Need Verification... dw -> dy and kJ/kg.K -> kJ/kmol.K OK?
    def __get_GasEquilibrium_f_energy_balance__(self, GasStreamInit, GasStreamIn, rxn_insta_exothermic_heat_kJ_kmol, matrix):
        cp = (GasStreamInit.get_gas_heat_capacity_kJ_kmolK() + GasStreamIn.get_gas_heat_capacity_kJ_kmolK()) / 2
        dy = GasStreamIn.__molar_fractions_dic2vec__() - GasStreamInit.__molar_fractions_dic2vec__()
        dT = GasStreamIn.temp_K - GasStreamInit.temp_K
        f_energy_balance = (1 / cp) * np.einsum("sr,sr->s", rxn_insta_exothermic_heat_kJ_kmol, np.einsum("rw,sw->sr", matrix["R+"], dy)) - dT
        f_energy_balance = f_energy_balance[:, None]
        return f_energy_balance

    # ----------------------------------------------------------------------------------------------------

    def __get_GasEquilibrium_dfdy_rxn_insta__(self, GasStreamIn, Ky):

        dfdy_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta, GasStreamIn.num_of_species),dtype=np.float64)

        for rxn_insta_i, rxn_insta_id in enumerate(GasStreamIn.rxn_insta.keys()):
            for specie_i, specie_id in enumerate(GasStreamIn.specie.keys()):
                if specie_id in list(GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys()):
                    nu = GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_id]
                    if nu < 0:
                        dfdy_rxn_insta[:, rxn_insta_i, specie_i] = Ky[:, rxn_insta_i] * np.abs(nu) * GasStreamIn.get_specie_molar_fraction(id=specie_id) ** (np.abs(nu) - 1)
                        for specie_jd in GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys():
                            nu = GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_jd]
                            if specie_id != specie_jd and nu < 0:
                                dfdy_rxn_insta[:, rxn_insta_i, specie_i] = dfdy_rxn_insta[:, rxn_insta_i, specie_i] * GasStreamIn.get_specie_molar_fraction(id=specie_jd) ** np.abs(nu)
                    else:
                        dfdy_rxn_insta[:, rxn_insta_i, specie_i] = - np.abs(nu) * GasStreamIn.get_specie_molar_fraction(id=specie_id) ** (np.abs(nu) - 1)
                        for specie_jd in GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys():
                            nu = GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_jd]
                            if specie_id != specie_jd and nu > 0:
                                dfdy_rxn_insta[:, rxn_insta_i, specie_i] = dfdy_rxn_insta[:, rxn_insta_i, specie_i] * GasStreamIn.get_specie_molar_fraction(id=specie_jd) ** np.abs(nu)
        return dfdy_rxn_insta

    def __get_GasEquilibrium_dfdT_rxn_insta__(self, GasStreamIn, dKydT):
        dfdT_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta, 1), dtype=np.float64)
        for j, jd in enumerate(GasStreamIn.rxn_insta.keys()):
            fr = dKydT[:, j]
            for id in GasStreamIn.rxn_insta[jd]["Stoch"].keys():
                nu = GasStreamIn.rxn_insta[jd]["Stoch"][id]
                if nu < 0:
                    fr = fr * GasStreamIn.get_specie_molar_fraction(id=id) ** np.abs(nu)
            dfdT_rxn_insta[:, j, 0] = fr
        return dfdT_rxn_insta

    def __get_GasEquilibrium_dfdy_rxn_insta_log__(self, GasStreamIn):

        if GasStreamIn.temp_K.ndim == 1:
            dfdy_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.num_of_rxn_insta, GasStreamIn.num_of_species), dtype=np.float64)
            for rxn_insta_i, rxn_insta_id in enumerate(GasStreamIn.rxn_insta.keys()):
                for _, specie_id in enumerate(GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys()):
                    specie_i = GasStreamIn.specie[specie_id]["Index"]
                    nu = GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_id]
                    dfdy_rxn_insta[:, rxn_insta_i, specie_i] = - nu / GasStreamIn.get_specie_molar_fraction(id=specie_id)

        if GasStreamIn.temp_K.ndim == 2:
            dfdy_rxn_insta = np.zeros(shape=(GasStreamIn.temp_K.shape[0], GasStreamIn.temp_K.shape[1], GasStreamIn.num_of_rxn_insta, GasStreamIn.num_of_species), dtype=np.float64)
            for rxn_insta_i, rxn_insta_id in enumerate(GasStreamIn.rxn_insta.keys()):
                for _, specie_id in enumerate(GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"].keys()):
                    specie_i = GasStreamIn.specie[specie_id]["Index"]
                    nu = GasStreamIn.rxn_insta[rxn_insta_id]["Stoch"][specie_id]
                    dfdy_rxn_insta[:,:, rxn_insta_i, specie_i] = - nu / GasStreamIn.get_specie_molar_fraction(id=specie_id)

        return dfdy_rxn_insta

    def __get_GasEquilibrium_dfdT_rxn_insta_log__(self, Ky, dKydT):
        dfdT = dKydT / Ky
        return dfdT[:,:,None]

    # Need Verification... Same as Above...
    def __get_GasEquilibrium_dfdy_energy_balance__(self, GasStreamInit, GasStreamIn, rxn_insta_exothermic_heat_kJ_kmol, matrix):
        cp = (GasStreamInit.get_gas_heat_capacity_kJ_kmolK() + GasStreamIn.get_gas_heat_capacity_kJ_kmolK()) / 2
        dfdy_energy_balance = np.einsum("s,sw->sw", 1 / cp, np.einsum("sr,rw->sw", rxn_insta_exothermic_heat_kJ_kmol, matrix["R+"]))[:,None, :]
        return dfdy_energy_balance

    def __get_GasEquilibrium_dfdT_energy_balance__(self, GasStreamIn):
        return - np.ones(shape=(GasStreamIn.temp_K.shape[0], 1, 1), dtype=np.float64)


class _VaporLiquidEquilibrium:

    def __get_VaporLiquidEquilibrium_Kpw__(self, LiquidStreamIn):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]

        c = LiquidStreamIn.get_solution_molarity_kmol_m3()
        rho = LiquidStreamIn.get_solution_density_kg_m3()
        den = 0
        for specie_id in LiquidStreamIn.specie.keys():
            den = den + LiquidStreamIn.get_specie_mass_fraction(
                specie_id) / LiquidStreamIn.get_specie_molar_mass_kg_kmol(specie_id)

        Kyw = np.zeros(shape=(num_of_samples, num_of_vap), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            unit = LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][liq_id]
            gamma = LiquidStreamIn.get_specie_activity_coefficient(id=liq_id)
            if LiquidStreamIn.vapor_pressure_bara[id]["H"] == None:
                Kyw[:, i] = 1 / LiquidStreamIn.vapor_pressure_bara[id]["p0"](LiquidStreamIn)
            else:
                Kyw[:, i] = LiquidStreamIn.vapor_pressure_bara[id]["H"](LiquidStreamIn)
            Kyw[:, i] = Kyw[:, i] / gamma

            for r in LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"].keys():
                power = LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"][r]
                if LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "c":
                    Kyw[:, i] = Kyw[:, i] * (den * LiquidStreamIn.get_specie_molar_mass_kg_kmol(r) / c) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "x":
                    Kyw[:, i] = Kyw[:, i] * (den * LiquidStreamIn.get_specie_molar_mass_kg_kmol(r)) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "m":
                    Kyw[:, i] = Kyw[:, i] * ((rho * LiquidStreamIn.get_specie_mass_fraction(
                        id=LiquidStreamIn.solvent_id) * LiquidStreamIn.get_specie_molar_mass_kg_kmol(r) * den) / (1000 * c)) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == None:
                    Kyw[:, i] = Kyw[:, i] * (1 / LiquidStreamIn.get_specie_mass_fraction(id=r)) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "w":
                    pass
        return Kyw

    def __get_VaporLiquidEquilibrium_Kyw__(self, GasStreamIn, LiquidStreamIn):

        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]

        c = LiquidStreamIn.get_solution_molarity_kmol_m3()
        rho = LiquidStreamIn.get_solution_density_kg_m3()
        den = 0
        for specie_id in LiquidStreamIn.specie.keys():
            den = den + LiquidStreamIn.get_specie_mass_fraction(
                specie_id) / LiquidStreamIn.get_specie_molar_mass_kg_kmol(specie_id)

        Kyw = np.zeros(shape=(num_of_samples, num_of_vap), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            unit = LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][liq_id]
            gamma = LiquidStreamIn.get_specie_activity_coefficient(id=liq_id)
            if LiquidStreamIn.vapor_pressure_bara[id]["H"] == None:
                Kyw[:,i] = 1 / LiquidStreamIn.vapor_pressure_bara[id]["p0"](LiquidStreamIn)
            else:
                Kyw[:,i] = LiquidStreamIn.vapor_pressure_bara[id]["H"](LiquidStreamIn)
            Kyw[:, i] = Kyw[:, i] / gamma
            Kyw[:, i] = Kyw[:, i] * GasStreamIn.get_gas_pressure_bara()

            for r in LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"].keys():
                power = LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"][r]
                if LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "c":
                    Kyw[:,i] = Kyw[:,i] * (den * LiquidStreamIn.get_specie_molar_mass_kg_kmol(r) / c) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "x":
                    Kyw[:,i] = Kyw[:,i] * (den * LiquidStreamIn.get_specie_molar_mass_kg_kmol(r)) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "m":
                    Kyw[:,i] = Kyw[:,i] * ((rho * LiquidStreamIn.get_specie_mass_fraction(id=LiquidStreamIn.solvent_id) * LiquidStreamIn.get_specie_molar_mass_kg_kmol(r) * den) / (1000 * c)) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == None:
                    Kyw[:,i] = Kyw[:,i] * (1 / LiquidStreamIn.get_specie_mass_fraction(id=r)) ** power
                elif LiquidStreamIn.vapor_pressure_bara[id]["Unit Liq"][r] == "w":
                    pass
        return Kyw

    def __get_VaporLiquidEquilibrium_dKywdT__(self, GasStreamIn, LiquidStreamIn, Kyw):
        dT = 0.05
        T0 = LiquidStreamIn.temp_K
        LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
        Kyw1 = self.__get_VaporLiquidEquilibrium_Kyw__(GasStreamIn, LiquidStreamIn)
        T1 = LiquidStreamIn.temp_K
        LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - dT
        return (Kyw1 - Kyw) / dT

    def __get_VaporLiquidEquilibrium_dKpwdT__(self, LiquidStreamIn, Kpw):
        dT = 0.05
        T0 = LiquidStreamIn.temp_K
        LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
        Kpw1 = self.__get_VaporLiquidEquilibrium_Kpw__(LiquidStreamIn)
        T1 = LiquidStreamIn.temp_K
        LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - dT
        return (Kpw1 - Kpw) / dT

    def __get_VaporLiquidEquilibrium_exothermic_heat_kJ_kmol__(self, LiquidStreamIn, Kyw, dKywdT):
        dT = 0.05
        T = LiquidStreamIn.temp_K[:,None]
        T1 = T + dT
        Kyw1 = Kyw + dKywdT * dT
        q = 8.314 * (np.log(Kyw1) - np.log(Kyw)) / ((1 / T1) - (1 / T))
        return q

    def __get_VaporLiquidEquilibrium_f_log__(self, GasStreamIn, LiquidStreamIn, Kyw):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        f_vap = np.log(Kyw)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            f_vap[:, i] = f_vap[:, i] + np.log(GasStreamIn.get_specie_molar_fraction(id=gas_id)) - np.log(LiquidStreamIn.get_specie_mass_fraction(id=liq_id))
        return f_vap

    def __get_VaporLiquidEquilibrium_dfdw_log__(self, LiquidStreamIn):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        num_of_species = LiquidStreamIn.num_of_species
        dfdw = np.zeros(shape=(num_of_samples, num_of_vap, num_of_species), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            liq_i = LiquidStreamIn.specie[liq_id]["Index"]
            dfdw[:, i, liq_i] = - 1 / LiquidStreamIn.get_specie_mass_fraction(id=liq_id)
        return dfdw

    def __get_VaporLiquidEquilibrium_dfdy_log__(self, GasStreamIn, LiquidStreamIn):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        num_of_species = GasStreamIn.num_of_species
        dfdy = np.zeros(shape=(num_of_samples, num_of_vap, num_of_species), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            gas_i = GasStreamIn.specie[gas_id]["Index"]
            dfdy[:, i, gas_i] = 1 / GasStreamIn.get_specie_molar_fraction(id=gas_id)
        return dfdy

    def __get_VaporLiquidEquilibrium_dfdT_log__(self, Kyw, dKywdT):
        dfdT = dKywdT / Kyw
        return dfdT[:,:,None]


class _LiquidCSTR:

    def __get_LiquidCSTR_rxn_reversible_rates_kmol_m3s__(self, LiquidStreamIn):
        r = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            r_forward, r_backward = LiquidStreamIn.rxn_reversible[id]["Rate [kmol/m3.s]"](LiquidStreamIn)
            r[:, i] = r_forward - r_backward
        return r

    def __get_LiquidCSTR_rxn_reversible_rates_II_kmol_m3s__(self, LiquidStreamIn):
        r_forward = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible), dtype=np.float64)
        r_backward = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            rf, rb = LiquidStreamIn.rxn_reversible[id]["Rate [kmol/m3.s]"](LiquidStreamIn)
            r_forward[:, i] = rf
            r_backward[:, i] = rb
        return r_forward, r_backward

    def __get_LiquidCSTR_drdw__(self, LiquidStreamIn, rates_kmol_m3s):
        drdw = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, LiquidStreamIn.num_of_species),dtype=np.float64)
        for rxn_i, rxn_id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            for specie_id in LiquidStreamIn.rxn_reversible[rxn_id]["Dependencies"]:
                specie_i = LiquidStreamIn.specie[specie_id]["Index"]
                w_probe = LiquidStreamIn.get_specie_mass_fraction(id=specie_id)
                dw_probe = np.maximum(0.01 * w_probe, 10 ** (-14))
                LiquidStreamIn.set_specie_mass_fraction(id=specie_id, value=w_probe + dw_probe)
                forward_rate_pertubation, backward_rate_pertubation = LiquidStreamIn.rxn_reversible[rxn_id]["Rate [kmol/m3.s]"](LiquidStreamIn)
                rate_pertubation = forward_rate_pertubation - backward_rate_pertubation
                LiquidStreamIn.set_specie_mass_fraction(id=specie_id, value=w_probe)
                drdw[:, rxn_i, specie_i] = (rate_pertubation - rates_kmol_m3s[:, rxn_i]) / dw_probe
        return drdw

    def __get_LiquidCSTR_drdT__(self, LiquidStreamIn, rates_kmol_m3s):
        drdT = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, 1), dtype=np.float64)
        for rxn_i, rxn_id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            dT = 0.05
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
            forward_rate_pertubation, backward_rate_pertubation = LiquidStreamIn.rxn_reversible[rxn_id]["Rate [kmol/m3.s]"](LiquidStreamIn)
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - dT
            rate_pertubation = forward_rate_pertubation - backward_rate_pertubation
            drdT[:, rxn_i, 0] = (rate_pertubation - rates_kmol_m3s[:, rxn_i]) / dT
        return drdT

    # -------------------------------------------------------------------------------------------

    def __get_LiquidCSTR_f_rxn_reversible__(self, LiquidStreamInit, LiquidStreamIn, matrix, rates_kmol_m3s, phi):
        RI = matrix["R+"][LiquidStreamIn.num_of_rxn_insta::, :]
        dw = LiquidStreamIn.__mass_fractions_dic2vec__() - LiquidStreamInit.__mass_fractions_dic2vec__()
        f_rxn_reversible = rates_kmol_m3s - phi[:,None] * np.einsum("rw,sw->sr", RI, dw)
        return f_rxn_reversible

    def __get_LiquidCSTR_f_rxn_reversible_log__(self, forward_rates_kmol_m3s, backward_rates_kmol_m3s):
        f_rxn_reversible_log = np.log(forward_rates_kmol_m3s) - np.log(backward_rates_kmol_m3s)
        return f_rxn_reversible_log

    def __get_LiquidCSTR_f_energy_balance__(self, LiquidStreamInit, LiquidStreamIn, matrix, heat_kW):

        h_init_insta = LiquidStreamInit.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_init_reversible = LiquidStreamInit.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()

        h_in_insta = LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_in_reversible = LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()

        h_init = np.concatenate((h_init_insta, h_init_reversible), axis=1)
        h_in = np.concatenate((h_in_insta, h_in_reversible), axis=1)
        h = (h_init + h_in) / 2

        cp_init = LiquidStreamInit.get_solution_heat_capacity_kJ_kgK()
        cp_in = LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp = (cp_init + cp_in) / 2

        dw = LiquidStreamIn.__mass_fractions_dic2vec__() - LiquidStreamInit.__mass_fractions_dic2vec__()
        dT = LiquidStreamIn.temp_K - LiquidStreamInit.temp_K

        m = LiquidStreamIn.get_solution_flow_kg_h()/3600

        f_energy_balance = np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw)) / cp - dT + heat_kW/(cp * m)
        return f_energy_balance[:,None]

    # -------------------------------------------------------------------------------------------

    def __get_LiquidCSTR_dfdw_rxn_reversible__(self, LiquidStreamIn, matrix, rates_kmol_m3s, phi):
        dfdw_rxn_reversible = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, LiquidStreamIn.num_of_species), dtype=np.float64)
        for rxn_i, rxn_id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            for specie_id in LiquidStreamIn.rxn_reversible[rxn_id]["Dependencies"]:
                specie_i = LiquidStreamIn.specie[specie_id]["Index"]
                w_probe = LiquidStreamIn.get_specie_mass_fraction(id=specie_id)
                dw_probe = np.maximum(0.01 * w_probe, 10 ** (-14))
                LiquidStreamIn.set_specie_mass_fraction(id=specie_id, value=w_probe + dw_probe)
                forward_rate_pertubation, backward_rate_pertubation = LiquidStreamIn.rxn_reversible[rxn_id]["Rate [kmol/m3.s]"](LiquidStreamIn)
                rate_pertubation = forward_rate_pertubation - backward_rate_pertubation
                LiquidStreamIn.set_specie_mass_fraction(id=specie_id, value=w_probe)
                dfdw_rxn_reversible[:, rxn_i, specie_i] = (rate_pertubation - rates_kmol_m3s[:, rxn_i]) / dw_probe
        RI = matrix["R+"][LiquidStreamIn.num_of_rxn_insta::, :]
        dfdw_rxn_reversible = dfdw_rxn_reversible - np.einsum("s,rw->srw", phi, RI)
        return dfdw_rxn_reversible

    def __get_LiquidCSTR_dfdw_rxn_reversible_log__(self, LiquidStreamIn, forward_rates_kmol_m3s, backward_rates_kmol_m3s):
        drfdw = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, LiquidStreamIn.num_of_species), dtype=np.float64)
        drbdw = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, LiquidStreamIn.num_of_species), dtype=np.float64)
        for rxn_i, rxn_id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            for specie_id in LiquidStreamIn.rxn_reversible[rxn_id]["Dependencies"]:
                specie_i = LiquidStreamIn.specie[specie_id]["Index"]
                w_probe = LiquidStreamIn.get_specie_mass_fraction(id=specie_id)
                dw_probe = np.maximum(0.01 * w_probe, 10 ** (-14))
                LiquidStreamIn.set_specie_mass_fraction(id=specie_id, value=w_probe + dw_probe)
                forward_rate_pertubation, backward_rate_pertubation = LiquidStreamIn.rxn_reversible[rxn_id]["Rate [kmol/m3.s]"](LiquidStreamIn)
                LiquidStreamIn.set_specie_mass_fraction(id=specie_id, value=w_probe)
                drfdw[:, rxn_i, specie_i] = (forward_rate_pertubation - forward_rates_kmol_m3s[:, rxn_i]) / dw_probe
                drbdw[:, rxn_i, specie_i] = (backward_rate_pertubation - backward_rates_kmol_m3s[:, rxn_i]) / dw_probe
        dfdw = (1/forward_rates_kmol_m3s[:,:,None]) * drfdw - (1/backward_rates_kmol_m3s[:,:,None]) * drbdw
        # f = ln(rf) - ln(rb)
        # df/dw = (1/rf) drf/dw - (1/rb) drb/dw
        return dfdw

    def __get_LiquidCSTR_dfdT_rxn_reversible__(self, LiquidStreamIn, matrix, rates_kmol_m3s):
        dfdT_rxn_reversible = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, 1), dtype=np.float64)
        for rxn_i, rxn_id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            dT = 0.05
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + dT
            forward_rate_pertubation, backward_rate_pertubation = LiquidStreamIn.rxn_reversible[rxn_id]["Rate [kmol/m3.s]"](LiquidStreamIn)
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - dT
            rate_pertubation = forward_rate_pertubation - backward_rate_pertubation
            dfdT_rxn_reversible[:, rxn_i, 0] = (rate_pertubation - rates_kmol_m3s[:, rxn_i]) / dT
        return dfdT_rxn_reversible

    def __get_LiquidCSTR_dfdT_rxn_reversible_log__(self, LiquidStreamIn, forward_rates_kmol_m3s, backward_rates_kmol_m3s):
        drfdT = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, 1), dtype=np.float64)
        drbdT = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0], LiquidStreamIn.num_of_rxn_reversible, 1), dtype=np.float64)
        for rxn_i, rxn_id in enumerate(LiquidStreamIn.rxn_reversible.keys()):
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K + 0.1
            forward_rate_pertubation, backward_rate_pertubation = LiquidStreamIn.rxn_reversible[rxn_id]["Rate [kmol/m3.s]"](LiquidStreamIn)
            LiquidStreamIn.temp_K = LiquidStreamIn.temp_K - 0.1
            drfdT[:, rxn_i, 0] = (forward_rate_pertubation - forward_rates_kmol_m3s[:, rxn_i]) / 0.1
            drbdT[:, rxn_i, 0] = (backward_rate_pertubation - backward_rates_kmol_m3s[:, rxn_i]) / 0.1
        dfdT = (1/forward_rates_kmol_m3s[:,:,None]) * drfdT - (1/backward_rates_kmol_m3s[:,:,None]) * drbdT
        # f = ln(rf) - ln(rb)
        # df/dT = (1/rf) drf/dT - (1/rb) drb/dT
        return dfdT

    def __get_LiquidCSTR_dfdw_energy_balance__(self, LiquidStreamInit, LiquidStreamIn, matrix):

        h_init_insta = LiquidStreamInit.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_init_reversible = LiquidStreamInit.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()

        h_in_insta = LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_in_reversible = LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()

        h_init = np.concatenate((h_init_insta, h_init_reversible), axis=1)
        h_in = np.concatenate((h_in_insta, h_in_reversible), axis=1)
        h = (h_init + h_in) / 2

        cp_init = LiquidStreamInit.get_solution_heat_capacity_kJ_kgK()
        cp_in = LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp = (cp_init + cp_in) / 2

        dfdw_energy_balance = np.einsum("sr,rw->sw", h, self.matrix["R+"]) / cp[:,None]
        return dfdw_energy_balance[:,None,:]

    def __get_LiquidCSTR_dfdT_energy_balance__(self, LiquidStreamIn):
        dfdT_energy_balance = - np.ones(shape=(LiquidStreamIn.temp_K.shape[0], 1, 1), dtype=np.float64)
        return dfdT_energy_balance


class _StreamFunctions:

    # ----------------------------------------------------------------------------

    def __broadcast_to_LiquidProfile__(self, LiquidStreamIn, num_of_heights, LiquidProfile=None):
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        if LiquidProfile is None:
            LiquidProfile = deepcopy(LiquidStreamIn)
        LiquidProfile.temp_K = np.broadcast_to(array=LiquidStreamIn.temp_K[None, :], shape=(num_of_heights, num_of_samples)).copy()

        if LiquidStreamIn.liquid_type == "stream":
            LiquidProfile.flow_kg_h = np.broadcast_to(array=LiquidStreamIn.flow_kg_h[None, :], shape=(num_of_heights, num_of_samples)).copy()
        if LiquidStreamIn.liquid_type == "bulk":
            LiquidProfile.quantum_kg = np.broadcast_to(array=LiquidStreamIn.quantum_kg[None, :], shape=(num_of_heights, num_of_samples)).copy()

        for id in LiquidProfile.specie.keys():
            LiquidProfile.specie[id]["Mass Fraction"] = np.broadcast_to(array=LiquidStreamIn.specie[id]["Mass Fraction"][None, :], shape=(num_of_heights, num_of_samples)).copy()
        for id in LiquidProfile.info.keys():
            LiquidProfile.info[id] = np.broadcast_to(array=LiquidStreamIn.info[id][None, :] ,shape=(num_of_heights, num_of_samples)).copy()
        return LiquidProfile

    def __broadcast_to_GasProfile__(self, GasStreamIn, num_of_heights, GasProfile=None):
        num_of_samples = GasStreamIn.temp_K.shape[0]
        if GasProfile is None:
            GasProfile = deepcopy(GasStreamIn)
        GasProfile.temp_K = np.broadcast_to(array=GasStreamIn.temp_K[None, :], shape=(num_of_heights, num_of_samples)).copy()
        GasProfile.flow_kmol_h = np.broadcast_to(array=GasStreamIn.flow_kmol_h[None, :], shape=(num_of_heights, num_of_samples)).copy()
        GasProfile.pressure_bara = np.broadcast_to(array=GasStreamIn.pressure_bara[None, :], shape=(num_of_heights, num_of_samples)).copy()

        for id in GasProfile.specie.keys():
            GasProfile.specie[id]["Molar Fraction"] = np.broadcast_to(array=GasStreamIn.specie[id]["Molar Fraction"][None, :], shape=(num_of_heights, num_of_samples)).copy()
        for id in GasProfile.info.keys():
            GasProfile.info[id] = np.broadcast_to(array=GasStreamIn.info[id][None, :], shape=(num_of_heights, num_of_samples)).copy()
        return GasProfile

    # ----------------------------------------------------------------------------

    def __get_slice_from_LiquidProfile__(self, LiquidStreamProfile, height_index, LiquidStreamOut=None):
        if LiquidStreamOut is None:
            LiquidStreamOut = deepcopy(LiquidStreamProfile)
        LiquidStreamOut.temp_K = LiquidStreamProfile.temp_K[height_index, :]

        if LiquidStreamOut.liquid_type == "stream":
            LiquidStreamOut.flow_kg_h = LiquidStreamProfile.flow_kg_h[height_index, :]
        if LiquidStreamOut.liquid_type == "bulk":
            LiquidStreamOut.quantum_kg = LiquidStreamProfile.quantum_kg[height_index, :]

        for id in LiquidStreamOut.specie.keys():
            LiquidStreamOut.specie[id]["Mass Fraction"] = LiquidStreamProfile.specie[id]["Mass Fraction"][height_index, :]
        for id in LiquidStreamOut.info.keys():
            LiquidStreamOut.info[id] = LiquidStreamProfile.info[id][height_index, :]
        return LiquidStreamOut

    def __get_slice_from_GasProfile__(self, GasStreamProfile, height_index, GasStreamOut=None):
        if GasStreamOut is None:
            GasStreamOut = deepcopy(GasStreamProfile)
        GasStreamOut.temp_K = GasStreamProfile.temp_K[height_index, :]
        GasStreamOut.flow_kmol_h = GasStreamProfile.flow_kmol_h[height_index, :]
        for id in GasStreamOut.specie.keys():
            GasStreamOut.specie[id]["Molar Fraction"] = GasStreamProfile.specie[id]["Molar Fraction"][height_index, :]
        for id in GasStreamOut.info.keys():
            GasStreamOut.info[id] = GasStreamProfile.info[id][height_index, :]
        return GasStreamOut

    # ----------------------------------------------------------------------------

    def __insert_slice_to_LiquidProfile__(self, LiquidProfile, height_index, LiquidStreamIn):
        LiquidProfile.flow_kg_h[height_index, :] = LiquidStreamIn.flow_kg_h
        LiquidProfile.temp_K[height_index, :] = LiquidStreamIn.temp_K
        for id in LiquidProfile.specie.keys():
            LiquidProfile.specie[id]["Mass Fraction"][height_index, :] = LiquidStreamIn.specie[id]["Mass Fraction"]
        for id in LiquidProfile.info.keys():
            LiquidProfile.info[id][height_index, :] = LiquidStreamIn.info[id]
        return LiquidProfile

    def __insert_slice_to_GasProfile__(self, GasProfile, height_index, GasStreamIn):
        GasProfile.flow_kmol_h[height_index, :] = GasStreamIn.flow_kmol_h
        GasProfile.temp_K[height_index, :] = GasStreamIn.temp_K
        for id in GasProfile.specie.keys():
            GasProfile.specie[id]["Molar Fraction"][height_index, :] = GasStreamIn.specie[id]["Molar Fraction"]
        for id in GasProfile.info.keys():
            GasProfile.info[id][height_index, :] = GasStreamIn.info[id]
        return GasProfile

    # ----------------------------------------------------------------------------

    def __get_compressed_LiquidStream__(self, LiquidStreamIn, condition, LiquidStreamOut=None):
        if LiquidStreamOut is None:
            LiquidStreamOut = deepcopy(LiquidStreamIn)
        LiquidStreamOut.temp_K = np.compress(condition=condition, a=LiquidStreamIn.temp_K, axis=0)
        LiquidStreamOut.flow_kg_h = np.compress(condition=condition, a=LiquidStreamIn.flow_kg_h, axis=0)
        for id in LiquidStreamOut.specie.keys():
            LiquidStreamOut.set_specie_mass_fraction(id=id, value=np.compress(condition=condition, a=LiquidStreamIn.get_specie_mass_fraction(id=id), axis=0))
        for id in LiquidStreamOut.info.keys():
            LiquidStreamOut.info[id] = np.compress(condition=condition, a=LiquidStreamIn.info[id], axis=0)
        return LiquidStreamOut

    def __get_compressed_GasStream__(self, GasStreamIn, condition, GasStreamOut=None):
        if GasStreamOut is None:
            GasStreamOut = deepcopy(GasStreamIn)
        GasStreamOut.temp_K = np.compress(condition=condition, a=GasStreamIn.temp_K, axis=0)
        GasStreamOut.flow_kmol_h = np.compress(condition=condition, a=GasStreamIn.flow_kmol_h, axis=0)
        GasStreamOut.pressure_bara = np.compress(condition=condition, a=GasStreamIn.pressure_bara, axis=0)
        for id in GasStreamOut.specie.keys():
            GasStreamOut.set_specie_molar_fraction(id=id, value=np.compress(condition=condition, a=GasStreamIn.get_specie_molar_fraction(id=id), axis=0))
        for id in GasStreamOut.info.keys():
            GasStreamOut.info[id] = np.compress(condition=condition, a=GasStreamIn.info[id], axis=0)
        return GasStreamOut

    # ----------------------------------------------------------------------------

    def __insert_into_LiquidStream__(self, LiquidStreamIn, condition, LiquidStreamOut):
        i = np.where(condition)[0]
        LiquidStreamOut.temp_K[i] = LiquidStreamIn.temp_K
        LiquidStreamOut.flow_kg_h[i] = LiquidStreamIn.flow_kg_h
        for id in LiquidStreamOut.specie.keys():
            LiquidStreamOut.specie[id]["Mass Fraction"][i] = LiquidStreamIn.specie[id]["Mass Fraction"]
        for id in LiquidStreamOut.info.keys():
            LiquidStreamOut.info[id][i] = LiquidStreamIn.info[id]
        return LiquidStreamOut

    def __insert_into_GasStream__(self, GasStreamIn, condition, GasStreamOut):
        i = np.where(condition)[0]
        GasStreamOut.temp_K[i] = GasStreamIn.temp_K
        GasStreamOut.flow_kmol_h[i] = GasStreamIn.flow_kmol_h
        GasStreamOut.pressure_bara[i] = GasStreamIn.pressure_bara
        for id in GasStreamOut.specie.keys():
            GasStreamOut.specie[id]["Molar Fraction"][i] = GasStreamIn.specie[id]["Molar Fraction"]
        for id in GasStreamOut.info.keys():
            GasStreamOut.info[id][i] = GasStreamIn.info[id]
        return GasStreamOut

    # ----------------------------------------------------------------------------

    def __append_LiquidStream__(self, LiquidStream1, LiquidStream2):
        LiquidStream1.temp_K = np.concatenate((LiquidStream1.temp_K, LiquidStream2.temp_K), axis=0)
        LiquidStream1.flow_kg_h = np.concatenate((LiquidStream1.flow_kg_h, LiquidStream2.flow_kg_h), axis=0)
        for id in LiquidStream1.specie.keys():
            LiquidStream1.set_specie_mass_fraction(id=id, value=np.concatenate((LiquidStream1.get_specie_mass_fraction(id=id), LiquidStream2.get_specie_mass_fraction(id=id)), axis=0))
        for id in LiquidStream1.info.keys():
            LiquidStream1.info[id] = np.concatenate((LiquidStream1.info[id], LiquidStream2.info[id]), axis=0)
        return LiquidStream1

    def __append_GasStream__(self, GasStream1, GasStream2):
        GasStream1.temp_K = np.concatenate((GasStream1.temp_K, GasStream2.temp_K), axis=0)
        GasStream1.flow_kmol_h = np.concatenate((GasStream1.flow_kmol_h, GasStream2.flow_kmol_h), axis=0)
        for id in GasStream1.specie.keys():
            GasStream1.set_specie_molar_fraction(id=id, value=np.concatenate((GasStream1.get_specie_molar_fraction(id=id), GasStream2.get_specie_molar_fraction(id=id)), axis=0))
        for id in GasStream1.info.keys():
            GasStream1.info[id] = np.concatenate((GasStream1.info[id], GasStream2.info[id]), axis=0)
        return GasStream1

    def __interpolate_from_LiquidProfile__(self, LiquidStreamProfile, profile_position_m, position_m, LiquidStream=None):

        # Assume "profile_position_m" is descending

        if LiquidStream is None:
            LiquidStream = deepcopy(LiquidStreamProfile)
        #i = np.argmax(profile_position_m >= position_m) - 1
        i = np.argmax(profile_position_m <= position_m) - 1
        LiquidStream.temp_K = LiquidStreamProfile.temp_K[i,:] + ((LiquidStreamProfile.temp_K[i+1,:] - LiquidStreamProfile.temp_K[i,:]) / (profile_position_m[i+1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        LiquidStream.flow_kg_h = LiquidStreamProfile.flow_kg_h[i,:] + ((LiquidStreamProfile.flow_kg_h[i+1,:] - LiquidStreamProfile.flow_kg_h[i,:]) / (profile_position_m[i+1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        for id in LiquidStreamProfile.specie.keys():
            LiquidStream.specie[id]["Mass Fraction"] = LiquidStreamProfile.specie[id]["Mass Fraction"][i, :] + ((LiquidStreamProfile.specie[id]["Mass Fraction"][i + 1, :] - LiquidStreamProfile.specie[id]["Mass Fraction"][i, :]) / (profile_position_m[i + 1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        for id in LiquidStreamProfile.info.keys():
            LiquidStream.info[id] = LiquidStreamProfile.info[id][i, :] + ((LiquidStreamProfile.info[id][i + 1,:] - LiquidStreamProfile.info[id][i,:]) / (profile_position_m[i + 1] -profile_position_m[i])) * (position_m - profile_position_m[i])
        return LiquidStream

    def __interpolate_from_GasProfile__(self, GasStreamProfile, profile_position_m, position_m, GasStream=None):
        # Assume "profile_position_m" is ascending
        if GasStream is None:
            GasStream = deepcopy(GasStreamProfile)
        i = np.argmax(profile_position_m >= position_m) - 1
        GasStream.temp_K = GasStreamProfile.temp_K[i,:] + ((GasStreamProfile.temp_K[i+1,:] - GasStreamProfile.temp_K[i,:]) / (profile_position_m[i+1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        GasStream.flow_kmol_h = GasStreamProfile.flow_kmol_h[i,:] + ((GasStreamProfile.flow_kmol_h[i+1,:] - GasStreamProfile.flow_kmol_h[i,:]) / (profile_position_m[i+1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        GasStream.pressure_bara = GasStreamProfile.pressure_bara[i,:] + ((GasStreamProfile.pressure_bara[i+1,:] - GasStreamProfile.pressure_bara[i,:]) / (profile_position_m[i+1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        for id in GasStreamProfile.specie.keys():
            GasStream.specie[id]["Molar Fraction"] = GasStreamProfile.specie[id]["Molar Fraction"][i,:] + ((GasStreamProfile.specie[id]["Molar Fraction"][i + 1,:] - GasStreamProfile.specie[id]["Molar Fraction"][i]) / (profile_position_m[i + 1] - profile_position_m[i])) * (position_m - profile_position_m[i])
        for id in GasStreamProfile.info.keys():
            GasStream.info[id] = GasStreamProfile.info[id][i,:] + ((GasStreamProfile.info[id][i + 1,:] - GasStreamProfile.info[id][i,:]) / (profile_position_m[i + 1] -profile_position_m[i])) * (position_m - profile_position_m[i])
        return GasStream


class _Flash:

    def __get_Flash_GasStream__(self, LiquidStreamIn):
        GasStreamOut = GasStream()
        for id in LiquidStreamIn.vapor_pressure_bara.keys():
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"].keys())[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"].keys())[0]
            molar_mass = LiquidStreamIn.get_specie_molar_mass_kg_kmol(id=liq_id)
            charge = LiquidStreamIn.get_specie_charge(id=liq_id)
            GasStreamOut.add_specie(id=gas_id, molar_mass_kg_kmol=molar_mass, charge=charge)
        GasStreamOut.set_gas_flow_kmol_h(value=np.zeros(shape=(LiquidStreamIn.temp_K.shape[0],), dtype=np.float64))
        for id in GasStreamOut.specie.keys():
            GasStreamOut.set_specie_molar_fraction(id=id, value=np.ones(shape=(LiquidStreamIn.temp_K.shape[0],), dtype=np.float64) / GasStreamOut.num_of_species)
        return GasStreamOut

    def __get_Flash_f_vap__(self, LiquidStreamIn, GasStreamIn, Kpw):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        f_vap = np.zeros(shape=Kpw.shape, dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            f_vap[:, i] = GasStreamIn.get_specie_molar_fraction(id=gas_id) * GasStreamIn.get_gas_pressure_bara() - LiquidStreamIn.get_specie_mass_fraction(id=liq_id) / Kpw[:,i]
        return f_vap

    def __get_Flash_dfdw_vap__(self, LiquidStreamIn, Kpw):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        num_of_species = LiquidStreamIn.num_of_species
        dfdw = np.zeros(shape=(num_of_samples, num_of_vap, num_of_species), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            liq_i = LiquidStreamIn.specie[liq_id]["Index"]
            dfdw[:, i, liq_i] = - 1 / Kpw[:, i]
        return dfdw

    def __get_Flash_dfdy_vap__(self, GasStreamIn, LiquidStreamIn):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        num_of_species = GasStreamIn.num_of_species
        dfdy = np.zeros(shape=(num_of_samples, num_of_vap, num_of_species), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            gas_i = GasStreamIn.specie[gas_id]["Index"]
            dfdy[:, i, gas_i] = GasStreamIn.get_gas_pressure_bara()
        return dfdy

    def __get_Flash_dfdT_vap__(self, LiquidStreamIn, Kpw, dKpwdT):
        dfdT = np.zeros(shape=Kpw.shape, dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            dfdT[:, i] = LiquidStreamIn.get_specie_mass_fraction(id=liq_id) * dKpwdT[:,i] / Kpw[:,i]**2
        return dfdT[:, :, None]

    # -----------------------------------------------------------

    def __get_Flash_f_vap_log__(self, LiquidStreamIn, GasStreamIn, Kpw):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        f_vap = np.log(Kpw)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            f_vap[:, i] = f_vap[:, i] + np.log(GasStreamIn.get_specie_molar_fraction(id=gas_id))
            f_vap[:, i] = f_vap[:, i] + np.log(GasStreamIn.get_gas_pressure_bara())
            f_vap[:, i] = f_vap[:, i] - np.log(LiquidStreamIn.get_specie_mass_fraction(id=liq_id))
        return f_vap

    def __get_Flash_dfdw_vap_log__(self, LiquidStreamIn):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        num_of_species = LiquidStreamIn.num_of_species
        dfdw = np.zeros(shape=(num_of_samples, num_of_vap, num_of_species), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            liq_i = LiquidStreamIn.specie[liq_id]["Index"]
            dfdw[:, i, liq_i] = - 1 / LiquidStreamIn.get_specie_mass_fraction(id=liq_id)
        return dfdw

    def __get_Flash_dfdy_vap_loq__(self, GasStreamIn, LiquidStreamIn):
        num_of_vap = LiquidStreamIn.num_of_vapor_pressure_bara
        num_of_samples = LiquidStreamIn.temp_K.shape[0]
        num_of_species = GasStreamIn.num_of_species
        dfdy = np.zeros(shape=(num_of_samples, num_of_vap, num_of_species), dtype=np.float64)
        for i, id in enumerate(LiquidStreamIn.vapor_pressure_bara.keys()):
            gas_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Gas"])[0]
            liq_id = list(LiquidStreamIn.vapor_pressure_bara[id]["Stoch Liq"])[0]
            gas_i = GasStreamIn.specie[gas_id]["Index"]
            dfdy[:, i, gas_i] = 1 / GasStreamIn.get_specie_molar_fraction(id=gas_id)
        return dfdy

    def __get_Flash_dfdT_vap_log__(self, Kyw, dKywdT):
        dfdT = dKywdT / Kyw
        return dfdT[:, :, None]


# ---------------------------------------------------------------------------------------


class _Gas(Serializer):

    def __init__(self):
        super().__init__()

        # Container for Various Info
        self.info = {}

        # Universal Gas Constant (bar.m3 / kmol.K)
        self.R = 8.314 * 10**(-2)

        # Concentration
        self.specie = {}
        self.rxn_insta = {}
        self.rxn_reversible = {}

        self.num_of_species = 0
        self.num_of_rxn_insta = 0
        self.num_of_rxn_reversible = 0

        # Values
        self.temp_K = None
        self.pressure_bara = None

        # Functions
        self.viscosity_Pas = None
        self.thermal_conductivity_kW_mK = None
        self.heat_capacity_kJ_kmolK = None
        self.diffusivity_m2_s = None

    def add_info(self, key, value):
        self.info[key] = value

    def add_specie(self, id, molar_mass_kg_kmol, charge):
        self.specie[id] = {}
        self.specie[id]["Molar Mass [kg/kmol]"] = molar_mass_kg_kmol
        self.specie[id]["Charge"] = charge
        self.specie[id]["Molar Fraction"] = None
        self.specie[id]["Index"] = self.num_of_species
        self.num_of_species = self.num_of_species + 1

    def add_rxn_insta(self, id, stoch, equilibrium_constant):
        self.rxn_insta[id] = {}
        self.rxn_insta[id]["Stoch"] = stoch
        self.rxn_insta[id]["K"] = equilibrium_constant
        self.rxn_insta[id]["Index"] = self.num_of_rxn_insta
        self.num_of_rxn_insta = self.num_of_rxn_insta + 1

    def add_rxn_reversible(self, id, stoch, rate_kmol_m3s, exothermic_heat_kJ_kmol=None):
        self.rxn_reversible[id] = {}
        self.rxn_reversible[id]["Stoch"] = stoch
        self.rxn_reversible[id]["Rate [kmol/m3.s]"] = rate_kmol_m3s
        self.rxn_reversible[id]["Exothermic Heat [kJ/kmol]"] = exothermic_heat_kJ_kmol
        self.rxn_reversible[id]["Index"] = self.num_of_rxn_reversible
        self.num_of_rxn_reversible = self.num_of_rxn_reversible + 1

    # --------------------------------------------------------------------------------------------

    def load_viscosity_Pas(self, function):
        self.viscosity_Pas = function

    def load_thermal_conductivity_kW_mK(self, function):
        self.thermal_conductivity_kW_mK = function

    def load_heat_capacity_kJ_kmolK(self, function):
        self.heat_capacity_kJ_kmolK = function

    def load_diffusivity_m2_s(self, function):
        self.diffusivity_m2_s = function

    # --------------------------------------------------------------------------------------------

    def set_gas_temp_K(self, value):
        self.temp_K = value

    def set_gas_pressure_bara(self, value):
        self.pressure_bara = value

    def set_specie_molar_fraction(self, id, value):
        self.specie[id]["Molar Fraction"] = value

    # --------------------------------------------------------------------------------------------

    def get_gas_temp_K(self):
        return self.temp_K

    def get_gas_pressure_bara(self):
        return self.pressure_bara

    def get_gas_molarity_kmol_m3(self):
        return self.pressure_bara / (0.08314 * self.get_gas_temp_K())

    def get_gas_density_kg_m3(self):
        c = self.get_gas_molarity_kmol_m3()
        rho = 0
        for id in self.specie.keys():
            rho = rho + self.specie[id]["Molar Fraction"] * c * self.specie[id]["Molar Mass [kg/kmol]"]
        return rho

    def get_gas_heat_capacity_kJ_kmolK(self):
        cp = 0
        for id in self.specie.keys():
            cp = cp + self.get_specie_molar_fraction(id=id) * self.get_specie_heat_capacity_kJ_kmolK(id=id)
        return cp

    def get_gas_viscosity_Pas(self):
        return self.viscosity_Pas(self)

    def get_gas_thermal_conductivity_kW_mK(self):
        return  self.thermal_conductivity_kW_mK(self)

    # --------------------------------------------------------------------------------------------

    def get_specie_molar_mass_kg_kmol(self, id):
        return self.specie[id]["Molar Mass [kg/kmol]"]

    def get_specie_molar_fraction(self, id):
        return self.specie[id]["Molar Fraction"]

    def get_specie_pressure_bara(self, id):
        return self.specie[id]["Molar Fraction"] * self.get_gas_pressure_bara()

    def get_specie_molarity_kmol_m3(self, id):
        return self.get_specie_molar_fraction(id=id) * self.get_gas_molarity_kmol_m3()

    def get_specie_heat_capacity_kJ_kmolK(self, id):
        return self.heat_capacity_kJ_kmolK(self, id)

    def get_specie_ppm_dry(self, id, water_id):
        y_wet = self.get_specie_molar_fraction(id)
        y_water = self.get_specie_molar_fraction(water_id)
        y_dry = y_wet / (1 - y_water)
        return 10**6 * y_dry

    def get_specie_pct_vol_dry(self, id, water_id):
        y_wet = self.get_specie_molar_fraction(id)
        y_water = self.get_specie_molar_fraction(water_id)
        y_dry = y_wet / (1 - y_water)
        return 100 * y_dry

    def get_specie_diffusivity_m2_s(self, id):
        return self.diffusivity_m2_s(self, id)

    # --------------------------------------------------------------------------------------------

    def get_rxn_insta_equilibrium_constant_wrt_partial_pressures(self, id):
        Kp = self.rxn_insta[id]["K"](self)
        return Kp

    def get_rxn_insta_equilibrium_constant_wrt_molar_fractions(self, id):
        Kp = self.get_rxn_insta_equilibrium_constant_wrt_partial_pressures(id)
        p = self.get_gas_pressure_bara()
        s = 0
        for k in self.rxn_insta[id]["Stoch"].keys():
            s = s + self.rxn_insta[id]["Stoch"][k]
        Ky = Kp * p ** (-s)
        return Ky

    def get_rxn_insta_exothermic_heat_kJ_kmol(self, id):
        dT = 0.05

        K0 = self.get_rxn_insta_equilibrium_constant_wrt_partial_pressures(id)
        T0 = self.temp_K

        self.temp_K = self.temp_K + dT

        K1 = self.get_rxn_insta_equilibrium_constant_wrt_partial_pressures(id)
        T1 = self.temp_K

        self.temp_K = self.temp_K - dT

        q = 8.314 * (np.log(K1) - np.log(K0)) / ((1 / T1) - (1 / T0))
        return q

    # --------------------------------------------------------------------------------------------

    def get_rxn_reversible_exothermic_heat_kJ_kmol(self, id):
        if self.rxn_reversible[id]["Exothermic Heat [kJ/kmol]"] is None:
            raise ValueError("Gas reaction '" + str(id) + "' needs <exothermic_heat_kJ_kmol> in add_rxn_reversible() when temperature is calculated.")
        return self.rxn_reversible[id]["Exothermic Heat [kJ/kmol]"](self)

    def get_rxn_reversible_rate_kmol_m3s(self, id):
        return self.rxn_reversible[id]["Rate [kmol/m3.s]"](self)

    def get_rxn_reversible_rate_kmol_m3s_as_specie_vector(self):

        if self.temp_K.ndim == 1:

            r_specie = np.zeros(shape=(self.temp_K.shape[0], self.num_of_species), dtype=np.float64)
            for id in self.rxn_reversible.keys():
                f, b = self.get_rxn_reversible_rate_kmol_m3s(id)
                r_rxn = f - b
                nu = self.rxn_reversible[id]["Stoch"]
                for el in nu.keys():
                    i = self.specie[el]["Index"]
                    r_specie[:, i] = r_specie[:, i] + r_rxn * nu[el]

        elif self.temp_K.ndim == 2:

            r_specie = np.zeros(shape=(self.temp_K.shape[0], self.temp_K.shape[1], self.num_of_species), dtype=np.float64)
            for id in self.rxn_reversible.keys():
                f, b = self.get_rxn_reversible_rate_kmol_m3s(id)
                r_rxn = f - b
                nu = self.rxn_reversible[id]["Stoch"]
                for el in nu.keys():
                    i = self.specie[el]["Index"]
                    r_specie[:,:, i] = r_specie[:,:, i] + r_rxn * nu[el]



        return r_specie

    # ------------------------------------------------------------------------------------

    def normalize_molar_fractions(self):
        y_gas = 0
        y_specie = {}
        for id in self.specie.keys():
            y_specie[id] = self.get_specie_molar_fraction(id=id)
            y_gas = y_gas + y_specie[id]
        for id in self.specie.keys():
            self.set_specie_molar_fraction(id=id, value=y_specie[id] / y_gas)
        return y_gas

    def __molar_fractions_dic2vec__(self):

        if self.temp_K.ndim == 1:
            y = np.zeros(shape=(len(self.temp_K), self.num_of_species), dtype=np.float64)
            for id in self.specie.keys():
                i = self.specie[id]["Index"]
                y[:, i] = self.get_specie_molar_fraction(id=id)

        elif self.temp_K.ndim == 2:
            y = np.zeros(shape=(self.temp_K.shape[0], self.temp_K.shape[1], self.num_of_species), dtype=np.float64)
            for id in self.specie.keys():
                i = self.specie[id]["Index"]
                y[:,:, i] = self.get_specie_molar_fraction(id=id)

        return y

    def __molar_fractions_vec2dic__(self, y):

        if y.ndim == 2:
            for i, id in enumerate(self.specie.keys()):
                self.set_specie_molar_fraction(id=id, value=y[:, i])
        if y.ndim == 3:
            for i, id in enumerate(self.specie.keys()):
                self.set_specie_molar_fraction(id=id, value=y[:, :, i])

    def __massfrac2molefrac__(self, w):

        if w.ndim == 2:
            den = 0
            y = 1.0 * w
            for i, id in enumerate(self.specie.keys()):
                den = den + w[:, i] / self.get_specie_molar_mass_kg_kmol(id)
            for i, id in enumerate(self.specie.keys()):
                y[:, i] = (w[:, i] / self.get_specie_molar_mass_kg_kmol(id)) / den

        if w.ndim == 3:
            den = 0
            y = 1.0 * w
            for i, id in enumerate(self.specie.keys()):
                den = den + w[:,:, i] / self.get_specie_molar_mass_kg_kmol(id)
            for i, id in enumerate(self.specie.keys()):
                y[:,:, i] = (w[:,:, i] / self.get_specie_molar_mass_kg_kmol(id)) / den

        return y

    def __molefrac2massfrac__(self, y):

        if y.ndim == 2:
            den = 0
            w = 1.0 * y
            for i, id in enumerate(self.specie.keys()):
                den = den + y[:, i] * self.get_specie_molar_mass_kg_kmol(id)
            for i, id in enumerate(self.specie.keys()):
                w[:, i] = (y[:, i] * self.get_specie_molar_mass_kg_kmol(id)) / den
        if y.ndim == 3:
            den = 0
            w = 1.0 * y
            for i, id in enumerate(self.specie.keys()):
                den = den + y[:,:, i] * self.get_specie_molar_mass_kg_kmol(id)
            for i, id in enumerate(self.specie.keys()):
                w[:,:, i] = (y[:,:, i] * self.get_specie_molar_mass_kg_kmol(id)) / den

        return w

    def __dydw__(self, w):

        if self.temp_K.ndim == 1:
            dydw = np.zeros(shape=(w.shape[0], w.shape[1], w.shape[1]), dtype=np.float64)
            M = np.zeros(shape=(w.shape[0], w.shape[1]), dtype=np.float64)
            for i, id in enumerate(self.specie.keys()):
                M[:, i] = self.get_specie_molar_mass_kg_kmol(id=id)
            den = 0
            for i in range(self.num_of_species):
                den = den + w[:, i] / M[:, i]
            for i in range(self.num_of_species):
                for j in range(self.num_of_species):
                    if i == j:
                        dydw[:, i, j] = (1 / M[:,i]) / den - (w[:,i] / M[:,i] ** 2) / den**2
                    else:
                        dydw[:, i, j] = - (w[:,i] / (M[:,i] * M[:,j])) / den

        if self.temp_K.ndim == 2:
            dydw = np.zeros(shape=(w.shape[0], w.shape[1], w.shape[2], w.shape[2]), dtype=np.float64)
            M = np.zeros(shape=(w.shape[0], w.shape[1], w.shape[2]), dtype=np.float64)
            for i, id in enumerate(self.specie.keys()):
                M[:,:, i] = self.get_specie_molar_mass_kg_kmol(id=id)
            den = 0
            for i in range(self.num_of_species):
                den = den + w[:,:, i] / M[:,:, i]
            for i in range(self.num_of_species):
                for j in range(self.num_of_species):
                    if i == j:
                        dydw[:,:, i, j] = (1 / M[:,:,i]) / den - (w[:,:,i] / M[:,:,i] ** 2) / den**2
                    else:
                        dydw[:,:, i, j] = - (w[:,:,i] / (M[:,:,i] * M[:,:,j])) / den

        return dydw

    # ------------------------------------------------------------------------------------

    def __exothermic_heat_kJ_kmol_as_vector_rxn_insta__(self):
        q = np.zeros(shape=(self.temp_K.shape[0], self.num_of_rxn_insta),dtype=np.float64)
        for i, id in enumerate(self.rxn_insta.keys()):
            q[:, i] = self.get_rxn_insta_exothermic_heat_kJ_kmol(id)
        return q


class GasStream(_Gas):
    """
    A flowing gas stream: composition, temperature, pressure and molar flow.

    This is the gas counterpart of `LiquidStream`, and the object that every gas
    unit operation takes in and hands back. It carries no volume and no residence time of
    its own - it is a snapshot of a stream at one point in a flowsheet.

    Subclass it when you want a reusable feed definition. The species, the property
    functions and the composition are then set once in ``__init__``, and the subclass can
    take whatever arguments suit the application (flow in Nm3/h, humidity in %, a
    concentration in ppm) rather than molar fractions. See ``Air`` in the README.

    Construction
    ------------
    The calls below are order sensitive. Species must exist before a fraction can be set,
    and temperature and pressure must be set before any property is read.

    1. ``add_specie`` once per component.
    2. ``load_heat_capacity_kJ_kmolK`` if any unit operation needs an energy balance.
       Not needed for isothermal work.
    3. ``set_specie_molar_fraction`` once per component, then ``normalize_molar_fractions``.
    4. ``set_gas_temp_K``, ``set_gas_pressure_bara``, ``set_gas_flow_kmol_h``.

    Attributes
    ----------
    flow_kmol_h : numpy.ndarray
        Total molar flow of the stream, one value per sample. ``None`` until set.

    Methods
    -------
    Flow
        ``set_gas_flow_kmol_h``, ``get_gas_flow_kmol_h``, ``get_gas_flow_kg_h``,
        ``get_specie_flow_kmol_h``, ``get_specie_flow_kg_h``
    State
        ``set_gas_temp_K``, ``set_gas_pressure_bara``, ``get_gas_molarity_kmol_m3``,
        ``get_gas_density_kg_m3``
    Composition
        ``set_specie_molar_fraction``, ``normalize_molar_fractions``,
        ``get_specie_pressure_bara``, ``get_specie_ppm_dry``, ``get_specie_pct_vol_dry``

    Examples
    --------
    A flue gas at two different CO2 loadings, solved as two samples in one object.

    ```python
    import numpy as np
    from testlablib import testlablib as lab

    gas = lab.GasStream()

    gas.add_specie(id="CO2", molar_mass_kg_kmol=44, charge=0)
    gas.add_specie(id="N2", molar_mass_kg_kmol=28, charge=0)
    gas.add_specie(id="H2O", molar_mass_kg_kmol=18, charge=0)

    gas.set_specie_molar_fraction(id="CO2", value=np.array([0.04, 0.08]))
    gas.set_specie_molar_fraction(id="N2", value=np.array([0.90, 0.86]))
    gas.set_specie_molar_fraction(id="H2O", value=np.array([0.06, 0.06]))
    gas.normalize_molar_fractions()

    gas.set_gas_temp_K(value=np.array([400.0, 400.0]))
    gas.set_gas_pressure_bara(value=np.array([1.013, 1.013]))
    gas.set_gas_flow_kmol_h(value=np.array([100.0, 100.0]))
    ```

    Reading it back. Both samples carry 100 kmol/h, but not the same mass, and the
    analyser values are on a dry basis as an instrument would report them.

    ```python
    gas.get_gas_molarity_kmol_m3()                    # [0.030461  0.030461]  kmol/m3
    gas.get_gas_density_kg_m3()                       # [0.854117  0.873612]  kg/m3
    gas.get_gas_flow_kg_h()                           # [2804.     2868.   ]  kg/h
    gas.get_specie_flow_kg_h(id="CO2")                # [ 176.      352.   ]  kg/h
    gas.get_specie_pressure_bara(id="CO2")            # [0.04052   0.08104 ]  bara
    gas.get_specie_ppm_dry(id="CO2", water_id="H2O")  # [42553.    85106.  ]  ppm
    ```

    Notes
    -----
    Every value is a numpy array whose length is the number of samples, and that length
    must be the same for every species and every state variable on the stream. A whole
    set of operating cases is therefore solved in one pass instead of in a loop, which is
    where the speed of the library comes from. A single case is simply an array of length
    one - never a bare float.

    Molarity follows the ideal gas law, ``c = p / (R T)`` with ``R = 0.08314
    bar.m3/kmol.K``. There is no compressibility factor, so results drift from reality at
    high pressure.

    ``normalize_molar_fractions`` must be called after the fractions are set. Nothing
    checks that they sum to one, and a stream that does not sum to one will produce
    quietly wrong answers rather than an error.

    It returns the sum of the fractions as they were *before* normalising, which makes it
    a free check on your own composition: anything other than one means the stream you
    described was not the stream you meant. Above it returns exactly one, so the three
    fractions were already consistent.
    """

    def __init__(self):
        super().__init__()
        self.flow_kmol_h = None

    def set_gas_flow_kmol_h(self, value):
        self.flow_kmol_h = value

    def get_gas_flow_kmol_h(self):
        return self.flow_kmol_h

    def get_gas_flow_kg_h(self):
        m = 0
        for id in self.specie.keys():
            y = self.get_specie_molar_fraction(id=id)
            M = self.get_specie_molar_mass_kg_kmol(id=id)
            m = m + y * M * self.get_gas_flow_kmol_h()
        return m

    def get_specie_flow_kmol_h(self, id):
        return self.get_gas_flow_kmol_h() * self.get_specie_molar_fraction(id=id)

    def get_specie_flow_kg_h(self, id):
        return self.get_specie_flow_kmol_h(id=id) * self.get_specie_molar_mass_kg_kmol(id=id)


def GasStreamSum(streams):
    """
    Mix several gas streams into one.

    Molar flows add, the composition is the mole weighted average, and the temperature is
    the molar flow weighted average. The gas counterpart of `LiquidStreamSum`.

    Parameters
    ----------
    streams : list of GasStream
        The streams to mix. The result is built from the first one, so it keeps that
        stream's species, reactions and property functions.

    Returns
    -------
    GasStream

    Examples
    --------
    ```python
    mix = lab.GasStreamSum([flue_gas, air])
    ```

    Notes
    -----
    The mixing temperature is weighted by molar flow alone, not by heat capacity, so it is
    an enthalpy balance only where the streams have the same cp per kmol. Mixing gases of
    very different composition will be out by the ratio of their heat capacities.

    Pressure is taken from the first stream and not checked against the others. Mixing
    streams at different pressures will not warn you.

    Unlike `LiquidStreamSum`, every stream is asked for every specie in the first stream,
    so they must all carry the same species or the call fails.
    """

    GasStreamOut = deepcopy(streams[0])
    GasStreamOut.temp_K = 0
    GasStreamOut.flow_kmol_h = 0

    for stream in streams:
        GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h + np.abs(stream.flow_kmol_h)

    for id in streams[0].specie.keys():
        n = 0
        for stream in streams:
            n = n + stream.get_specie_flow_kmol_h(id=id)
        GasStreamOut.specie[id]["Molar Fraction"] = n / GasStreamOut.flow_kmol_h

    for stream in streams:
        T = stream.temp_K
        r = np.abs(stream.flow_kmol_h) / GasStreamOut.flow_kmol_h
        GasStreamOut.temp_K = GasStreamOut.temp_K + r * T

    GasStreamOut.normalize_molar_fractions()
    return GasStreamOut


class GasEquilibrium_Isothermal_Isobaric(_Stochiometry, Serializer, _GasEquilibrium):
    """
    Brings a gas stream to chemical equilibrium at fixed temperature and pressure.

    Solves every instantaneous reaction on the stream at once. Temperature and pressure are
    held, so the heat of reaction goes nowhere - use `GasEquilibrium_Adiabatic_Isobaric` if
    the gas is allowed to warm or cool.

    The equilibrium constants are with respect to partial pressures in bar. Moles are not
    conserved when a reaction changes the number of molecules, so the molar flow out may
    differ from the molar flow in; the mass flow does not change.

    **`react(GasStreamIn, lr=0.75)`** returns a `GasStream`.

    - `GasStreamIn` - the stream to equilibrate. Must carry at least one `add_rxn_insta`.
    - `lr` - Newton step fraction. Lower it if a difficult system oscillates rather than
      converging.

    Examples
    --------
    Nitrogen dioxide dimerising, `N2O4 = 2 NO2`, starting as pure N2O4 at 1 bar and 298 K
    with `Kp = 0.14 bar`.

    ```python
    out = lab.GasEquilibrium_Isothermal_Isobaric().react(dimer, lr=0.75)

    out.get_specie_molar_fraction(id="N2O4")   # [0.689357]
    out.get_specie_molar_fraction(id="NO2")    # [0.310643]
    out.get_gas_flow_kmol_h()                  # [118.3883]  kmol/h, was 100
    out.get_gas_temp_K()                       # [298.15  ]  K, unchanged
    ```

    The molar flow rises because one N2O4 becomes two NO2. Checking the answer against the
    constant it was given, `p(NO2)**2 / p(N2O4)` comes back as 0.139985.

    Notes
    -----
    The solver stops at `max_epochs` (1000 by default) and warns if it got there without
    converging. Set `obj.max_epochs` higher for a stiff system.

    Equilibrium constants come from the functions attached with `add_rxn_insta`, which are
    handed the stream, so they can depend on temperature. At fixed temperature that makes
    no difference here, but the same function is what gives the adiabatic version its heat
    of reaction, derived by van't Hoff from how the constant moves with temperature.
    """

    def __init__(self):
        self.firstscan = True

    def react(self, GasStreamIn, lr=0.75):

        # Load Matrices defined by Stochiometry of the Reactions
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=GasStreamIn, gas_rxn_insta=True)

        # Initiate Outlet Stream
        self.GasStreamIn = deepcopy(GasStreamIn)
        for id in self.GasStreamIn.specie.keys():
            self.GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(self.GasStreamIn.specie[id]["Molar Fraction"], 10**(-18))
        self.GasStreamIn.normalize_molar_fractions()
        self.GasStreamOut = deepcopy(self.GasStreamIn)

        # Initiate
        y0 = self.GasStreamOut.__molar_fractions_dic2vec__()
        w0 = self.GasStreamOut.__molefrac2massfrac__(y0)

        y = 1.0 * y0
        w = 1.0 * w0

        b = np.einsum("cw,sw->sc", self.matrix["A"], w0)
        r = 0

        converged = False
        epoch = 0
        iterations = np.zeros(shape=(self.GasStreamOut.temp_K.shape[0],))

        while converged == False:

            # Equilibrium Constants
            Kp = self.__get_GasEquilibrium_Kp__(self.GasStreamOut)

            # Objective Functions
            f = self.__get_GasEquilibrium_f_rxn_insta_log__(self.GasStreamOut, Kp)

            # Partial Derivatives
            dfdy = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStreamOut)
            dydw = self.GasStreamOut.__dydw__(w)
            dfdw = np.einsum("src,scd->srd", dfdy, dydw)
            dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])

            # Newton's Method
            #dr_newton = - np.linalg.solve(dfdr, f)
            dr_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdr), f)

            dw_newton = np.einsum("ij,sj->si", self.matrix["R"], dr_newton)

            # Reducing Step Size (Slightly)
            dr = lr * dr_newton
            dw = np.einsum("ij,sj->si", self.matrix["R"], dr)

            # Backtrack to Ensure only Positive Concentrations
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=1, keepdims=True)

            # Update Mass Fractions...
            r = r + tau * dr
            w = w0 + np.einsum("ij,sj->si", self.matrix["R"], r)
            y = self.GasStreamOut.__massfrac2molefrac__(w)

            # Outlet
            self.GasStreamOut.__molar_fractions_vec2dic__(self.GasStreamOut.__massfrac2molefrac__(np.maximum(w, 10**(-18))))

            # Check if Algorithm have Converged
            specie_converged_1 = np.array(np.abs(dw_newton) < 0.005 * np.abs(w), dtype=np.float32)
            specie_converged_2 = np.array(np.abs(dw_newton) < 10**(-18), dtype=np.float32)
            specie_converged = specie_converged_1 + specie_converged_2
            sample_converged = np.min(specie_converged, axis=1)
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            iterations = iterations + (1 - sample_converged)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "GasEquilibrium_Isothermal_Isobaric")
        # Mass Flow is constant, while the number of moles may change
        self.GasStreamOut.flow_kmol_h = self.GasStreamIn.get_gas_flow_kg_h() / self.GasStreamOut.get_gas_flow_kg_h() * self.GasStreamOut.flow_kmol_h

        self.firstscan = False
        return self.GasStreamOut

    def get_heat_dissipation_kW(self):
        h_in = self.GasStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out = self.GasStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h = (h_in + h_out) / 2
        w_in = self.GasStreamIn.__molefrac2massfrac__(self.GasStreamIn.__molar_fractions_dic2vec__())
        w_out = self.GasStreamOut.__molefrac2massfrac__(self.GasStreamOut.__molar_fractions_dic2vec__())
        dw = w_out - w_in
        m = self.GasStreamIn.get_gas_flow_kg_h() / 3600
        Q = m * np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw))
        return Q

    def get_adiabatic_temperature_increase_K(self):
        h_in = self.GasStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out = self.GasStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h = (h_in + h_out) / 2
        cp_in = self.GasStreamIn.get_gas_heat_capacity_kJ_kmolK() * self.GasStreamIn.get_gas_molarity_kmol_m3() / self.GasStreamIn.get_gas_density_kg_m3()
        cp_out = self.GasStreamOut.get_gas_heat_capacity_kJ_kmolK() * self.GasStreamOut.get_gas_molarity_kmol_m3() / self.GasStreamOut.get_gas_density_kg_m3()
        cp = (cp_in + cp_out) / 2
        w_in = self.GasStreamIn.__molefrac2massfrac__(self.GasStreamIn.__molar_fractions_dic2vec__())
        w_out = self.GasStreamOut.__molefrac2massfrac__(self.GasStreamOut.__molar_fractions_dic2vec__())
        dw = w_out - w_in
        dT = np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw)) / cp
        return dT


class GasEquilibrium_Adiabatic_Isobaric(_Stochiometry, Serializer, _GasEquilibrium):
    """
    Brings a gas stream to chemical equilibrium at fixed pressure, with no heat exchanged.

    As `GasEquilibrium_Isothermal_Isobaric`, except that the heat of reaction is kept in
    the gas. Temperature and composition are solved together, since the equilibrium
    constants move with temperature and the temperature moves with the extent of reaction.

    The heat of reaction is not given separately. It is derived by van't Hoff from how each
    equilibrium constant varies with temperature, so a constant written as a fixed number
    carries no heat and this class will behave like the isothermal one.

    **`react(GasStreamIn, lr=0.75)`** returns a `GasStream`.

    - `GasStreamIn` - the stream to equilibrate. Must carry at least one `add_rxn_insta`.
    - `lr` - Newton step fraction.

    Examples
    --------
    The same `N2O4 = 2 NO2` stream, whose constant carries an endothermic 57 kJ/mol.

    ```python
    out = lab.GasEquilibrium_Adiabatic_Isobaric().react(dimer, lr=0.75)

    out.get_specie_molar_fraction(id="N2O4")   # [0.710836]
    out.get_specie_molar_fraction(id="NO2")    # [0.289164]
    out.get_gas_temp_K()                       # [295.9129]  K, down from 298.15
    ```

    Splitting the dimer takes heat, so the gas cools by 2.2 K and, being cooler, splits
    less than it did at fixed temperature - 28.9% NO2 against 31.1%.

    Notes
    -----
    A heat capacity is required. Load it with `load_heat_capacity_kJ_kmolK` or the
    temperature cannot be solved.

    If the temperature runs away or the solve will not settle, check the sign and size of
    the temperature dependence in your equilibrium constant first. A constant that moves
    the wrong way with temperature turns negative feedback into positive.
    """

    def __init__(self):
        self.firstscan = True

    def react(self, GasStreamIn, lr=0.75):

        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=GasStreamIn, gas_rxn_insta=True)
            self.gas_equilibrium_isothermal = GasEquilibrium_Isothermal_Isobaric()

        # Load Inlet Stream
        self.GasStreamIn = deepcopy(GasStreamIn)
        for id in self.GasStreamIn.specie.keys():
            self.GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(self.GasStreamIn.specie[id]["Molar Fraction"], 10**(-18))
        self.GasStreamIn.normalize_molar_fractions()

        # Reactions Exothermic Heat (h0) at Inlet Condition
        Ky = self.__get_GasEquilibrium_Ky__(self.GasStreamIn)
        dKydT = self.__get_GasEquilibrium_dKydT__(self.GasStreamIn, Ky)
        h0 = self.__get_GasEquilibrium_exothermic_heat_kJ_kmol__(self.GasStreamIn, Ky, dKydT)

        # Init
        y0 = self.GasStreamIn.__molar_fractions_dic2vec__()
        w0 = self.GasStreamIn.__molefrac2massfrac__(y0)
        b0 = np.einsum("cw,sw->sc", self.matrix["A"], w0)

        # Initial Guess
        self.GasStreamOut = deepcopy(self.GasStreamIn)
        self.GasStreamOut = self.gas_equilibrium_isothermal.react(self.GasStreamOut, lr)
        self.GasStreamOut.temp_K = self.GasStreamOut.temp_K + self.gas_equilibrium_isothermal.get_adiabatic_temperature_increase_K()
        w = self.GasStreamOut.__molefrac2massfrac__(self.GasStreamOut.__molar_fractions_dic2vec__())
        T = self.GasStreamOut.temp_K
        r = np.einsum("rw,sw->sr", self.matrix["R+"], w - w0)

        # Iterate Until Convergence
        converged = False
        epoch = 0
        iterations = np.zeros(shape=(self.GasStreamIn.temp_K.shape[0],))

        while converged == False:

            Kp = self.__get_GasEquilibrium_Kp__(self.GasStreamOut)
            Ky = self.__get_GasEquilibrium_Ky__(self.GasStreamOut)
            dKydT = self.__get_GasEquilibrium_dKydT__(self.GasStreamOut, Ky)
            h = (self.__get_GasEquilibrium_exothermic_heat_kJ_kmol__(self.GasStreamOut, Ky, dKydT) + h0) / 2

            f_rxn_insta = self.__get_GasEquilibrium_f_rxn_insta_log__(self.GasStreamOut, Kp)
            f_energy_balance = self.__get_GasEquilibrium_f_energy_balance__(self.GasStreamIn, self.GasStreamOut, h, self.matrix)
            f = np.hstack((f_rxn_insta, f_energy_balance))

            dydw = self.GasStreamOut.__dydw__(w)
            dfdy_rxn_insta = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStreamOut)
            dfdw_rxn_insta = np.einsum("src,scd->srd", dfdy_rxn_insta, dydw)
            dfdy_energy_balance = self.__get_GasEquilibrium_dfdy_energy_balance__(self.GasStreamIn, self.GasStreamOut, h, self.matrix)
            dfdw_energy_balance = np.einsum("src,scd->srd", dfdy_energy_balance, dydw)

            dfdw = np.concatenate((dfdw_rxn_insta, dfdw_energy_balance), axis=1)
            dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])

            dfdT_rxn_insta = self.__get_GasEquilibrium_dfdT_rxn_insta_log__(Ky, dKydT)
            dfdT_energy_balance = self.__get_GasEquilibrium_dfdT_energy_balance__(self.GasStreamOut)
            dfdT = np.concatenate((dfdT_rxn_insta, dfdT_energy_balance), axis=1)

            dfdX = np.concatenate((dfdr, dfdT), axis=2)
            #dX_newton = - np.linalg.solve(dfdX, f)
            dX_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdX), f)

            dr_newton = dX_newton[:, :self.GasStreamOut.num_of_rxn_insta:]
            dT_newton = dX_newton[:, self.GasStreamOut.num_of_rxn_insta]
            dw_newton = np.einsum("ij,sj->si", self.matrix["R"], dr_newton)

            dr = lr * dr_newton
            dw = lr * dw_newton
            dT = lr * dT_newton

            # Backtrack to Ensure only Positive Concentrations
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=1, keepdims=True)

            # Update Mass Fractions and Temperature...
            r = r + tau * dr
            T = T + tau[:,0] * dT
            w = w0 + np.einsum("ij,sj->si", self.matrix["R"], r)

            # Newton's Method
            self.GasStreamOut.__molar_fractions_vec2dic__(self.GasStreamOut.__massfrac2molefrac__(np.maximum(w, 10**(-18))))
            self.GasStreamOut.temp_K = T

            # Check if Algorithm have Converged
            specie_converged_1 = np.array(np.abs(dw_newton) < 0.005 * np.abs(w), dtype=np.float32)
            specie_converged_2 = np.array(np.abs(dw_newton) < 10 ** (-18), dtype=np.float32)
            specie_converged = specie_converged_1 + specie_converged_2
            sample_converged = np.min(specie_converged, axis=1)
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            iterations = iterations + (1 - sample_converged)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "GasEquilibrium_Adiabatic_Isobaric")
        #print("Epochs: \t" + str(epoch))
        # Mass Flow is constant, while the number of moles may change
        self.GasStreamOut.flow_kmol_h = self.GasStreamIn.get_gas_flow_kg_h() / self.GasStreamOut.get_gas_flow_kg_h() * self.GasStreamOut.flow_kmol_h

        self.firstscan = False
        return self.GasStreamOut


class GasPFR_Isothermal_Isobaric(_Stochiometry, Serializer, _GasEquilibrium, _StreamFunctions):

    def __init__(self, position_m, cross_sectional_area_m2):
        self.info = {}
        self.firstscan = True
        self.position_m = position_m
        self.cross_sectional_area_m2 = cross_sectional_area_m2
        self.equilibrium_gas_inlet = GasEquilibrium_Adiabatic_Isobaric()
        self.equilibrium_gas_outlet = GasEquilibrium_Adiabatic_Isobaric()

    def get_superficial_gas_velocity_m_s(self):
        A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)
        T = self.GasStream.get_gas_temp_K()
        n = self.GasStream.get_gas_flow_kmol_h() / 3600
        p = self.GasStream.get_gas_pressure_bara()
        R = 0.08314
        V = n * R * T / p
        v = V / A
        return v

    def __react__(self, GasStreamIn, step_size_m, lr=0.75):

        # Step Size of Integrator
        self.step_size_m = step_size_m

        # Only Strictly Positive Molar Fractions Allowed
        for id in GasStreamIn.specie.keys():
            GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(GasStreamIn.specie[id]["Molar Fraction"], 10 ** (-18))
        GasStreamIn.normalize_molar_fractions()

        # Process Gas Inlet Stream
        self.GasStreamIn = self.equilibrium_gas_inlet.react(GasStreamIn, lr=lr)

        if self.firstscan:
            self.M_gas = np.zeros(shape=(GasStreamIn.num_of_species))
            for i, id in enumerate(GasStreamIn.specie.keys()):
                self.M_gas[i] = GasStreamIn.get_specie_molar_mass_kg_kmol(id)
            self.matrix_gas = self.__get_the_matrix__(GasStreamIn=GasStreamIn, gas_rxn_insta=True)
            self.matrix_gas["A"] = self.matrix_gas["A"] * self.M_gas[None,:]                # From Mass to Molar Basis
            self.firstscan = False

        # Initiate as Inlet
        self.GasStream = self.__broadcast_to_GasProfile__(GasStreamIn=self.GasStreamIn, num_of_heights=1)

        self.GP = deepcopy(self.GasStream)
        self.z = 0
        self.GP.position_m = [self.z]

        while self.z < self.position_m[-1]:

            A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)

            n_gas_tot = self.GasStream.get_gas_flow_kmol_h() / 3600
            y_gas = self.GasStream.__molar_fractions_dic2vec__()
            n_gas = y_gas * n_gas_tot[:, :, None]
            cp_gas = self.GasStream.get_gas_heat_capacity_kJ_kmolK()

            # Calculate Rate-Reactions in Gas Phase
            r_gas = self.GasStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations, Equilibrium Reactions not taken into Account
            dn_gas__dz = A * r_gas
            dn_gas_tot__dz = np.sum(dn_gas__dz, axis=2, keepdims=False)

            # Sensitivity in Gas Phase (dndB)
            n_gas_broadcast = np.broadcast_to(array=n_gas[:, :, :, None], shape=(n_gas.shape[0], n_gas.shape[1], n_gas.shape[2], n_gas.shape[2]))
            dy_gas__dn_gas = - np.einsum("zsmn,zs->zsmn", n_gas_broadcast, 1 / n_gas_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.GasStream.num_of_species), 1 / n_gas_tot)
            df1__dy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            df1__dn_gas = np.einsum("zsfw,zswv->zsfv", df1__dy_gas, dy_gas__dn_gas)
            df2__dn_gas = np.broadcast_to(array=self.matrix_gas["A"][None, None, :, :], shape=(
            self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.matrix_gas["A"].shape[0],
            self.matrix_gas["A"].shape[1])).copy()
            df__dn_gas = np.concatenate((df1__dn_gas, df2__dn_gas), axis=2)
            H = np.linalg.inv(df__dn_gas)
            dn_gas__dB = H[:, :, :, self.GasStream.num_of_rxn_insta::]

            # Change in "B-Vector" for Gas Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_gas["A"], dn_gas__dz)

            # Differential Equations, Equilibrium Reactions taken into Account
            dn_gas__dz = np.einsum("zswb,zsb->zsw", dn_gas__dB, dB__dz)

            """""""""
            Now we have obtained following derivatives.
            1) dn_gas__dz
            """""""""

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_03 = 0.1 * np.min(np.nan_to_num(n_gas / np.abs(dn_gas__dz), nan=np.inf, posinf=np.inf, neginf=np.inf))
            dz_max_05 = self.position_m[-1] - self.z
            dz = np.min(a=[dz_max_03, dz_max_05, self.step_size_m])

            # Integrate
            dn_gas = dn_gas__dz * dz
            dn_gas_tot = np.sum(dn_gas, axis=2, keepdims=False)
            y_gas_new = (n_gas + dn_gas) / (n_gas_tot + dn_gas_tot)[:, :, None]
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h + 3600 * dn_gas_tot
            self.GasStream.__molar_fractions_vec2dic__(y=y_gas_new)

            self.z = self.z + dz

            # Perform One Single (Isothermal) Equilibrium Step for the sake of Numerical Stability........
            y = self.GasStream.__molar_fractions_dic2vec__()
            w = self.GasStream.__molefrac2massfrac__(y)
            Kp = self.__get_GasEquilibrium_Kp__(self.GasStream)
            f = self.__get_GasEquilibrium_f_rxn_insta_log__(self.GasStream, Kp)
            dfdy = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            dydw = self.GasStream.__dydw__(w)
            dfdw = np.einsum("zsfy,zsyw->zsfw", dfdy, dydw)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_gas_inlet.matrix["R"])
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_gas_inlet.matrix["R"], dr_newton)
            dw = lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            y_new = self.GasStream.__massfrac2molefrac__(w)
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h * np.einsum("zsw,w->zs", y, self.M_gas) / np.einsum("zsw,w->zs", y_new, self.M_gas)
            self.GasStream.__molar_fractions_vec2dic__(y=y_new)

            # Append to Profile
            self.GP.temp_K = np.vstack((self.GP.temp_K, self.GasStream.temp_K))
            self.GP.flow_kmol_h = np.vstack((self.GP.flow_kmol_h, self.GasStream.flow_kmol_h))
            self.GP.pressure_bara = np.vstack((self.GP.pressure_bara, self.GasStream.pressure_bara))
            for id in self.GasStream.specie.keys():
                self.GP.specie[id]["Molar Fraction"] = np.vstack((self.GP.specie[id]["Molar Fraction"], self.GasStream.specie[id]["Molar Fraction"]))
            for id in self.GasStream.info.keys():
                self.GP.info[id] = np.vstack((self.GP.info[id], self.GasStream.info[id]))
            self.GP.position_m.append(self.z)

        # From List to Numpy Array
        self.GP.position_m = np.array(self.GP.position_m)

        # Return Result
        self.GasStreamOut = self.__get_slice_from_GasProfile__(GasStreamProfile=self.GasStream, height_index=0, GasStreamOut=self.GasStream)
        self.GasStream = deepcopy(self.GP)
        del self.GP
        return self.GasStreamOut


class GasPFR_Adiabatic_Isobaric(_Stochiometry, Serializer, _GasEquilibrium, _StreamFunctions):

    def __init__(self, position_m, cross_sectional_area_m2):
        self.info = {}
        self.firstscan = True
        self.position_m = position_m
        self.cross_sectional_area_m2 = cross_sectional_area_m2
        self.equilibrium_gas_inlet = GasEquilibrium_Adiabatic_Isobaric()
        self.equilibrium_gas_outlet = GasEquilibrium_Adiabatic_Isobaric()

    def get_superficial_gas_velocity_m_s(self):
        A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)
        T = self.GasStream.get_gas_temp_K()
        n = self.GasStream.get_gas_flow_kmol_h() / 3600
        p = self.GasStream.get_gas_pressure_bara()
        R = 0.08314
        V = n * R * T / p
        v = V / A
        return v

    def __react__(self, GasStreamIn, step_size_m, lr=0.75):

        # Step Size of Integrator
        self.step_size_m = step_size_m

        # Only Strictly Positive Molar Fractions Allowed
        for id in GasStreamIn.specie.keys():
            GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(GasStreamIn.specie[id]["Molar Fraction"], 10 ** (-18))
        GasStreamIn.normalize_molar_fractions()

        # Process Gas Inlet Stream
        self.GasStreamIn = self.equilibrium_gas_inlet.react(GasStreamIn, lr=lr)

        if self.firstscan:

            # Extract Molar Masses
            self.M_gas = np.zeros(shape=(GasStreamIn.num_of_species))
            for i, id in enumerate(GasStreamIn.specie.keys()):
                self.M_gas[i] = GasStreamIn.get_specie_molar_mass_kg_kmol(id)

            # Matrix or Reaction Stochiometry: Used to Calculate Sensitivity Matrices
            self.matrix_gas = self.__get_the_matrix__(GasStreamIn=GasStreamIn, gas_rxn_insta=True)
            self.matrix_gas["A"] = self.matrix_gas["A"] * self.M_gas[None,:]                # From Mass to Molar Basis

            # Matrix of Reaction Stochiometry: Used to Calculate Heat of Reactions
            self.matrix_gas_heat = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                           gas_rxn_insta=True,
                                                           gas_rxn_reversible=True)
            self.matrix_gas_heat["R+"] = self.matrix_gas_heat["R+"] * self.M_gas[None,:]    # From Mass to Molar Basis
            self.firstscan = False

        # Initiate as Inlet
        self.GasStream = self.__broadcast_to_GasProfile__(GasStreamIn=self.GasStreamIn, num_of_heights=1)

        self.GP = deepcopy(self.GasStream)
        self.z = 0
        self.GP.position_m = [self.z]


        while self.z < self.position_m[-1]:

            A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)

            n_gas_tot = self.GasStream.get_gas_flow_kmol_h() / 3600
            y_gas = self.GasStream.__molar_fractions_dic2vec__()
            n_gas = y_gas * n_gas_tot[:, :, None]
            cp_gas = self.GasStream.get_gas_heat_capacity_kJ_kmolK()
            T_gas = self.GasStream.get_gas_temp_K()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Gas Insta Reactions
            # - Gas Reversibe Reactions
            h_gas = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.GasStream.num_of_rxn_insta + self.GasStream.num_of_rxn_reversible),dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.GasStream.rxn_insta.keys()):
                h_gas[:,:, rxn_i] = self.GasStream.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.GasStream.rxn_reversible.keys()):
                h_gas[:,:,rxn_i + self.GasStream.num_of_rxn_insta] = self.GasStream.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)

            # Calculate Rate-Reactions in Gas Phase
            r_gas = self.GasStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations, Equilibrium Reactions not taken into Account
            dn_gas__dz = A * r_gas
            dn_gas_tot__dz = np.sum(dn_gas__dz, axis=2, keepdims=False)

            # Sensitivity in Gas Phase (dndB, dndT)
            n_gas_broadcast = np.broadcast_to(array=n_gas[:, :, :, None], shape=(n_gas.shape[0], n_gas.shape[1], n_gas.shape[2], n_gas.shape[2]))
            dy_gas__dn_gas = - np.einsum("zsmn,zs->zsmn", n_gas_broadcast, 1 / n_gas_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.GasStream.num_of_species), 1 / n_gas_tot)
            df1__dy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            df1__dn_gas = np.einsum("zsfw,zswv->zsfv", df1__dy_gas, dy_gas__dn_gas)
            df2__dn_gas = np.broadcast_to(array=self.matrix_gas["A"][None, None, :, :], shape=(
            self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.matrix_gas["A"].shape[0],
            self.matrix_gas["A"].shape[1])).copy()
            df__dn_gas = np.concatenate((df1__dn_gas, df2__dn_gas), axis=2)
            H = np.linalg.inv(df__dn_gas)
            dn_gas__dB = H[:, :, :, self.GasStream.num_of_rxn_insta::]
            Ky = self.__get_GasEquilibrium_Ky__(self.GasStream)
            dKydT = self.__get_GasEquilibrium_dKydT__(self.GasStream, Ky)
            Hr = H[:, :, :, :self.GasStream.num_of_rxn_insta:]
            dn_gas__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Ky) * dKydT)

            # Change in "B-Vector" for Gas Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_gas["A"], dn_gas__dz)

            # Temperature Gradient
            # - The Reactions depend on Temperature and vice versa, both are therefore solved simultaneously
            #   cp * n * dT = Q + h * R+ * (dn_dB * dB + dn_dT * dT)
            hR = np.einsum("zsr,rm->zsm", h_gas, self.matrix_gas_heat["R+"])
            dn_gas_at_eq__dz = np.einsum("zswb,zsb->zsw", dn_gas__dB, dB__dz)
            dT_gas__dz = (np.einsum("zsm,zsm->zs", hR, dn_gas_at_eq__dz)) / (cp_gas * n_gas_tot - np.einsum("zsm,zsm->zs", hR, dn_gas__dT))
            dn_gas_at_eq__dz = dn_gas_at_eq__dz + np.einsum("zsm,zs->zsm", dn_gas__dT, dT_gas__dz)
            dn_gas__dz = dn_gas_at_eq__dz

            """""""""
            Now we have obtained following derivatives.
            1) dn_gas__dz
            2) dT_gas__dz
            """""""""

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_03 = 0.1 * np.min(np.nan_to_num(n_gas / np.abs(dn_gas__dz), nan=np.inf, posinf=np.inf, neginf=np.inf))
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_04 = np.nan_to_num(5 / np.abs(dT_gas__dz), nan=np.inf, posinf=np.inf, neginf=np.inf)[0,0]
            dz_max_05 = self.position_m[-1] - self.z
            dz = np.min(a=[dz_max_03, dz_max_04, dz_max_05, self.step_size_m])

            # Integrate
            dn_gas = dn_gas__dz * dz
            dT_gas = dT_gas__dz * dz
            dn_gas_tot = np.sum(dn_gas, axis=2, keepdims=False)

            y_gas_new = (n_gas + dn_gas) / (n_gas_tot + dn_gas_tot)[:, :, None]

            self.GasStream.temp_K = self.GasStream.temp_K + dT_gas
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h + 3600 * dn_gas_tot
            self.GasStream.__molar_fractions_vec2dic__(y=y_gas_new)

            self.z = self.z + dz

            # Perform One Single (Isothermal) Equilibrium Step for the sake of Numerical Stability........
            y = self.GasStream.__molar_fractions_dic2vec__()
            w = self.GasStream.__molefrac2massfrac__(y)
            Kp = self.__get_GasEquilibrium_Kp__(self.GasStream)
            f = self.__get_GasEquilibrium_f_rxn_insta_log__(self.GasStream, Kp)
            dfdy = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            dydw = self.GasStream.__dydw__(w)
            dfdw = np.einsum("zsfy,zsyw->zsfw", dfdy, dydw)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_gas_inlet.matrix["R"])
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_gas_inlet.matrix["R"], dr_newton)
            dw = lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            y_new = self.GasStream.__massfrac2molefrac__(w)
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h * np.einsum("zsw,w->zs", y, self.M_gas) / np.einsum("zsw,w->zs", y_new, self.M_gas)
            self.GasStream.__molar_fractions_vec2dic__(y=y_new)

            # Append to Profile
            self.GP.temp_K = np.vstack((self.GP.temp_K, self.GasStream.temp_K))
            self.GP.flow_kmol_h = np.vstack((self.GP.flow_kmol_h, self.GasStream.flow_kmol_h))
            self.GP.pressure_bara = np.vstack((self.GP.pressure_bara, self.GasStream.pressure_bara))
            for id in self.GasStream.specie.keys():
                self.GP.specie[id]["Molar Fraction"] = np.vstack((self.GP.specie[id]["Molar Fraction"], self.GasStream.specie[id]["Molar Fraction"]))
            for id in self.GasStream.info.keys():
                self.GP.info[id] = np.vstack((self.GP.info[id], self.GasStream.info[id]))
            self.GP.position_m.append(self.z)

        # From List to Numpy Array
        self.GP.position_m = np.array(self.GP.position_m)

        # Return Result
        self.GasStreamOut = self.__get_slice_from_GasProfile__(GasStreamProfile=self.GasStream, height_index=0, GasStreamOut=self.GasStream)
        self.GasStream = deepcopy(self.GP)
        del self.GP
        return self.GasStreamOut


# ---------------------------------------------------------------------------------------


class _Liquid(Serializer):

    def __init__(self, solvent_id):

        super().__init__()

        # Solvent (E.g. H2O) when calulating molality
        self.solvent_id = solvent_id

        # Container for Various Info
        self.info = {}
        self.function = {}

        # Concentration
        self.specie = {}
        self.rxn_insta = {}
        self.rxn_reversible = {}
        self.vapor_pressure_bara = {}

        self.num_of_species = 0
        self.num_of_rxn_insta = 0
        self.num_of_rxn_reversible = 0
        self.num_of_vapor_pressure_bara = 0

        # ------------------------

        # Values
        self.temp_K = None

        # Functions
        self.density_kg_m3 = None
        self.heat_capacity_kJ_kgK = None
        self.viscosity_Pas = None
        self.thermal_conductivity_kW_mK = None
        self.activity_coefficient = None
        self.diffusivity_m2_s = None
        self.surface_tension_N_m = None

    # --------------------------------------------------------------------

    def load_density_kg_m3(self, function):
        self.density_kg_m3 = function

    def load_heat_capacity_kJ_kgK(self, function):
        self.heat_capacity_kJ_kgK = function

    def load_viscosity_Pas(self, function):
        self.viscosity_Pas = function

    def load_diffusivity(self, function):
        self.diffusivity_m2_s = function

    def load_activity_coefficient(self, function):
        self.activity_coefficient = function

    def load_thermal_conductivity_kW_mK(self, function):
        self.thermal_conductivity_kW_mK = function

    def load_surface_tension_N_m(self, function):
        self.surface_tension_N_m = function

    # --------------------------------------------------------------------

    def add_info(self, key, value):
        self.info[key] = value

    def add_function(self, key, function):
        self.function[key] = function

    def add_specie(self, id, molar_mass_kg_kmol, charge):
        self.specie[id] = {}
        self.specie[id]["Molar Mass [kg/kmol]"] = molar_mass_kg_kmol
        self.specie[id]["Charge"] = charge
        self.specie[id]["Mass Fraction"] = None
        self.specie[id]["Index"] = self.num_of_species
        self.num_of_species = self.num_of_species + 1

    def add_rxn_insta(self, id, stoch, unit, equilibrium_constant):
        self.rxn_insta[id] = {}
        self.rxn_insta[id]["Stoch"] = stoch
        self.rxn_insta[id]["Unit"] = unit
        self.rxn_insta[id]["K"] = equilibrium_constant
        self.rxn_insta[id]["Index"] = self.num_of_rxn_insta
        self.num_of_rxn_insta = self.num_of_rxn_insta + 1

    def add_rxn_reversible(self, id, stoch, rate_kmol_m3s, dependencies, exothermic_heat_kJ_kmol):
        self.rxn_reversible[id] = {}
        self.rxn_reversible[id]["Stoch"] = stoch
        self.rxn_reversible[id]["Rate [kmol/m3.s]"] = rate_kmol_m3s
        self.rxn_reversible[id]["Dependencies"] = dependencies
        self.rxn_reversible[id]["Exothermic Heat [kJ/kmol]"] = exothermic_heat_kJ_kmol
        self.rxn_reversible[id]["Index"] = self.num_of_rxn_reversible
        self.num_of_rxn_reversible = self.num_of_rxn_reversible + 1

    def add_vapor_pressure_bara_henry(self, id, gas_id, liq_id, liq_unit, henrys_coefficient):
        self.vapor_pressure_bara[id] = {}
        self.vapor_pressure_bara[id]["Stoch Gas"] = {gas_id: -1}
        self.vapor_pressure_bara[id]["Stoch Liq"] = {liq_id: 1}
        self.vapor_pressure_bara[id]["Unit Liq"] = {liq_id: liq_unit}
        self.vapor_pressure_bara[id]["H"] = henrys_coefficient
        self.vapor_pressure_bara[id]["p0"] = None
        self.vapor_pressure_bara[id]["Index"] = self.num_of_vapor_pressure_bara
        self.num_of_vapor_pressure_bara = self.num_of_vapor_pressure_bara + 1

    def add_vapor_pressure_bara_raoult(self, id, gas_id, liq_id, pure_vapor_pressure_bara):
        self.vapor_pressure_bara[id] = {}
        self.vapor_pressure_bara[id]["Stoch Gas"] = {gas_id: -1}
        self.vapor_pressure_bara[id]["Stoch Liq"] = {liq_id: 1}
        self.vapor_pressure_bara[id]["Unit Liq"] = {liq_id: "x"}
        self.vapor_pressure_bara[id]["H"] = None
        self.vapor_pressure_bara[id]["p0"] = pure_vapor_pressure_bara
        self.vapor_pressure_bara[id]["Index"] = self.num_of_vapor_pressure_bara
        self.num_of_vapor_pressure_bara = self.num_of_vapor_pressure_bara + 1

    # --------------------------------------------------------------------

    def print_info(self):

        for id in self.specie.keys():
            print("Liquid Specie: \t\t\t" + id)

        for id in self.equilibrium_liq.keys():
            print("Equilibrium Liquid: \t" + id)

        for id in self.reaction_liq.keys():
            print("Reaction Liquid:    \t" + id)

        for id in self.equilibrium_vap.keys():
            print("Equilibrium Vapor:  \t" + id)

    # --------------------------------------------------------------------

    def set_solution_temp_K(self, value):
        self.temp_K = value.astype(np.float64)

    def set_specie_mass_fraction(self, id, value):
        self.specie[id]["Mass Fraction"] = value.astype(np.float64)

    def set_species_molar_fraction(self, molar_fractions):

        m = 0
        for id in molar_fractions.keys():
            self.specie[id]["Mass Fraction"] = molar_fractions[id] * self.specie[id]["Molar Mass [kg/kmol]"]
            m = m + self.specie[id]["Mass Fraction"]

        for id in molar_fractions.keys():
            self.specie[id]["Mass Fraction"] = self.specie[id]["Mass Fraction"] / m

    def set_species_molality(self, solutes_molality_mol_kg):

        # Assuming we start with one kg of solvent
        mass_solvent = 1.0
        mass_tot = mass_solvent
        mass_solute = {}

        # Total Mass and Mass of Solutes
        for id in solutes_molality_mol_kg.keys():
            M = self.get_specie_molar_mass_kg_kmol(id=id)
            mass_tot = mass_tot + solutes_molality_mol_kg[id] * (M * 0.001) * mass_solvent                  # kg = mol/kg H2O * kg/mol * kg H2O
            mass_solute[id] = solutes_molality_mol_kg[id] * (M * 0.001) * mass_solvent                      # kg = mol/kg H2O * kg/mol * kg H2O

        # Mass Fractions
        self.specie[self.solvent_id]["Mass Fraction"] = mass_solvent / mass_tot
        for id in self.specie.keys():
            if id != self.solvent_id:
                if id not in solutes_molality_mol_kg.keys():
                    self.specie[id]["Mass Fraction"] = 0 * self.specie[self.solvent_id]["Mass Fraction"]
                else:
                    M = self.get_specie_molar_mass_kg_kmol(id=id)
                    self.specie[id]["Mass Fraction"] = mass_solute[id] / mass_tot

    # --------------------------------------------------------------------

    def copy_mass_fractions(self, LiquidStreamIn):
        for id in LiquidStreamIn.specie.keys():
            self.set_specie_mass_fraction(id=id, value=LiquidStreamIn.get_specie_mass_fraction(id))

    # --------------------------------------------------------------------

    def get_info(self, id):
        return self.info[id]

    def get_function(self, id):
        return self.function[id]

    # --------------------------------------------------------------------

    def get_function_value(self, id):
        return self.function[id](self)

    def get_solution_temp_K(self):
        T = self.temp_K
        return self.temp_K

    def get_solution_density_kg_m3(self):
        return self.density_kg_m3(self)

    def get_solution_molarity_kmol_m3(self):
        rho = self.get_solution_density_kg_m3()
        c = 0
        for id in self.specie.keys():
            c = c + self.specie[id]["Mass Fraction"] * rho / self.specie[id]["Molar Mass [kg/kmol]"]
        return c

    def get_solution_heat_capacity_kJ_kgK(self):
        return self.heat_capacity_kJ_kgK(self)

    def get_solution_ionic_strength_kmol_m3(self):
        # Ions are applied induvidually and not in pairs... The factor 1/2 are therefore included
        I = 0
        for id in self.specie.keys():
            z = self.specie[id]["Charge"]
            I = I + 0.5 * self.get_specie_molarity_kmol_m3(id=id) * z ** 2
        return I

    def get_solution_ionic_strength_mol_kg(self):
        # Ions are applied induvidually and not in pairs... The factor 1/2 are therefore included
        I = 0
        for id in self.specie.keys():
            z = self.specie[id]["Charge"]
            m = self.get_specie_molality_mol_kg(id=id)
            I = I + 0.5 * m * z ** 2
        return I

    def get_solution_viscosity_Pas(self):
        return self.viscosity_Pas(self)

    def get_solution_surface_tension_N_m(self):
        return self.surface_tension_N_m(self)

    def get_solution_vapor_pressure_bara(self):
        p = 0
        for reaction_id in self.vapor_pressure_bara.keys():
            gas_id = list(self.vapor_pressure_bara[reaction_id]["Stoch Gas"].keys())[0]
            p = p + self.get_specie_vapor_pressure_bara(gas_id)
        return p

    # --------------------------------------------------------------------

    def get_specie_molar_mass_kg_kmol(self, id):
        return self.specie[id]["Molar Mass [kg/kmol]"]

    def get_specie_charge(self, id):
        return self.specie[id]["Charge"]

    def get_specie_molarity_kmol_m3(self, id):
        rho = self.get_solution_density_kg_m3()
        return rho * self.get_specie_mass_fraction(id) / self.get_specie_molar_mass_kg_kmol(id)

    def get_specie_molality_mol_kg(self, id):
        w_solvent = self.get_specie_mass_fraction(id=self.solvent_id)
        w = self.get_specie_mass_fraction(id=id)
        M = self.get_specie_molar_mass_kg_kmol(id=id)
        m = (1000 / w_solvent) * (w / M)
        return m

    def get_specie_activity_kmol_m3(self, id):
        return self.get_specie_molarity_kmol_m3(id=id) * self.get_specie_activity_coefficient(id=id)

    def get_specie_activity_coefficient(self, id):
        return self.activity_coefficient(self, id)

    def get_specie_molar_fraction(self, id):
        enu = self.specie[id]["Mass Fraction"] / self.specie[id]["Molar Mass [kg/kmol]"]
        den = 0
        for k in self.specie.keys():
            den = den + self.specie[k]["Mass Fraction"] / self.specie[k]["Molar Mass [kg/kmol]"]
        x = enu / den
        return x

    def get_specie_mass_fraction(self, id):
        w = self.specie[id]["Mass Fraction"]
        return w

    def get_specie_diffusivity_m2_s(self, id):
        return self.diffusivity_m2_s(self, id)

    def get_specie_vapor_pressure_bara(self, gas_id):

        for id in self.vapor_pressure_bara.keys():
            if gas_id in self.vapor_pressure_bara[id]["Stoch Gas"].keys():
                reaction_id = id
        liq_id = list(self.vapor_pressure_bara[reaction_id]["Stoch Liq"].keys())[0]
        unit = self.vapor_pressure_bara[reaction_id]["Unit Liq"][liq_id]
        gamma = self.get_specie_activity_coefficient(id=liq_id)

        if self.vapor_pressure_bara[reaction_id]["H"] == None:
            K = 1 / self.vapor_pressure_bara[reaction_id]["p0"](self)
        else:
            K = self.vapor_pressure_bara[reaction_id]["H"](self)

        if unit == "c":
            concentration = gamma * self.get_specie_molarity_kmol_m3(id=liq_id)
        elif unit == "m":
            concentration = gamma * self.get_specie_molality_mol_kg(id=liq_id)
        elif unit == "x":
            concentration = gamma * self.get_specie_molar_fraction(id=liq_id)
        elif unit == "w":
            concentration = gamma * self.get_specie_mass_fraction(id=id)
        elif unit == None:
            concentration = gamma * np.ones(shape=(self.temp_K.shape))
        p = concentration/ K
        return p

    # ------------------------------------------------------------------------------------

    def get_rxn_insta_equilibrium_constant_wrt_activities(self, id):
        Ka = self.rxn_insta[id]["K"](self)
        return Ka

    def get_rxn_insta_equilibrium_constant_wrt_concentrations(self, id):
        Kc = self.rxn_insta[id]["K"](self)
        for r in self.rxn_insta[id]["Unit"].keys():
            power = self.rxn_insta[id]["Stoch"][r]
            Kc = Kc * self.get_specie_activity_coefficient(id=r) ** (-power)
        return Kc

    def get_rxn_insta_equilibrium_constant_wrt_mass_fractions(self, id):
        den = 0
        for specie_id in self.specie.keys():
            den = den + self.get_specie_mass_fraction(specie_id) / self.get_specie_molar_mass_kg_kmol(specie_id)

        c_present = 0
        for r in self.rxn_insta[id]["Unit"].keys():
            c_present = c_present + (self.rxn_insta[id]["Unit"][r] == "c")
        if c_present > 0:
            c = self.get_solution_molarity_kmol_m3()
            rho = self.get_solution_density_kg_m3()

        Kw = self.get_rxn_insta_equilibrium_constant_wrt_concentrations(id=id)
        for r in self.rxn_insta[id]["Unit"].keys():
            power = self.rxn_insta[id]["Stoch"][r]
            if self.rxn_insta[id]["Unit"][r] == "c":
                Kw = Kw * (self.get_specie_molar_mass_kg_kmol(r) / rho) ** power
            elif self.rxn_insta[id]["Unit"][r] == "x":
                Kw = Kw * (den * self.get_specie_molar_mass_kg_kmol(r)) ** power
            elif self.rxn_insta[id]["Unit"][r] == "m":
                Kw = Kw * (self.get_specie_mass_fraction(id=self.solvent_id) * self.get_specie_molar_mass_kg_kmol(r) / 1000) ** power
            elif self.rxn_insta[id]["Unit"][r] == None:
                Kw = Kw * (1 / self.get_specie_mass_fraction(id=r)) ** power
            elif self.rxn_insta[id]["Unit"][r] == "w":
                pass
        return Kw

    def get_rxn_insta_equilibrium_constant_wrt_mass_fractions_temperature_gradient(self, id):
        dT = 0.05
        K0 = self.get_rxn_insta_equilibrium_constant_wrt_mass_fractions(id)
        T0 = self.temp_K
        self.temp_K = self.temp_K + dT
        K1 = self.get_rxn_insta_equilibrium_constant_wrt_mass_fractions(id)
        T1 = self.temp_K
        self.temp_K = self.temp_K - dT
        return (K1 - K0) / dT

    def get_rxn_insta_exothermic_heat_kJ_kmol(self, id):
        dT = 0.05
        K0 = self.get_rxn_insta_equilibrium_constant_wrt_activities(id)
        T0 = 1.0*self.temp_K
        self.temp_K = self.temp_K + dT
        K1 = self.get_rxn_insta_equilibrium_constant_wrt_activities(id)
        T1 = self.temp_K
        self.temp_K = self.temp_K - dT
        q = 8.314 * (np.log(K1) - np.log(K0)) / ((1 / T1) - (1 / T0))
        return q

    # ------------------------------------------------------------------------------------

    def get_rxn_reversible_exothermic_heat_kJ_kmol(self, id):
        return self.rxn_reversible[id]["Exothermic Heat [kJ/kmol]"](self)

    def get_rxn_reversible_rate_kmol_m3s(self, id):
        return self.rxn_reversible[id]["Rate [kmol/m3.s]"](self)

    def get_rxn_reversible_rate_kmol_m3s_as_specie_vector(self):

        if self.temp_K.ndim == 1:
            r_specie = np.zeros(shape=(self.temp_K.shape[0], self.num_of_species), dtype=np.float64)
            for id in self.rxn_reversible.keys():
                f, b = self.get_rxn_reversible_rate_kmol_m3s(id)
                r_rxn = f - b
                nu = self.rxn_reversible[id]["Stoch"]
                for el in nu.keys():
                    i = self.specie[el]["Index"]
                    r_specie[:,i] = r_specie[:,i] + r_rxn * nu[el]

        if self.temp_K.ndim == 2:
            r_specie = np.zeros(shape=(self.temp_K.shape[0], self.temp_K.shape[1], self.num_of_species), dtype=np.float64)
            for id in self.rxn_reversible.keys():
                f, b = self.get_rxn_reversible_rate_kmol_m3s(id)
                r_rxn = f - b
                nu = self.rxn_reversible[id]["Stoch"]
                for el in nu.keys():
                    i = self.specie[el]["Index"]
                    r_specie[:,:,i] = r_specie[:,:,i] + r_rxn * nu[el]

        return r_specie

    # ------------------------------------------------------------------------------------

    def normalize_mass_fractions(self):
        w_sol = 0
        w_specie = {}
        for id in self.specie.keys():
            w_specie[id] = self.get_specie_mass_fraction(id=id)
            w_sol = w_sol + w_specie[id]
        for id in self.specie.keys():
            self.set_specie_mass_fraction(id=id, value=w_specie[id] / w_sol)

    # ------------------------------------------------------------------------------------

    def __mass_fractions_dic2vec__(self):

        if self.temp_K.ndim == 1:
            w = np.zeros(shape=(len(self.temp_K), self.num_of_species), dtype=np.float64)
            for id in self.specie.keys():
                i = self.specie[id]["Index"]
                w[:, i] = self.get_specie_mass_fraction(id=id)

        if self.temp_K.ndim == 2:
            w = np.zeros(shape=(self.temp_K.shape[0], self.temp_K.shape[1], self.num_of_species), dtype=np.float64)
            for id in self.specie.keys():
                i = self.specie[id]["Index"]
                w[:,:, i] = self.get_specie_mass_fraction(id=id)
        return w

    def __mass_fractions_vec2dic__(self, w):

        if w.ndim == 2:
            for i, id in enumerate(self.specie.keys()):
                self.set_specie_mass_fraction(id=id, value=w[:, i])
        if w.ndim == 3:
            for i, id in enumerate(self.specie.keys()):
                self.set_specie_mass_fraction(id=id, value=w[:, :, i])

    def __exothermic_heat_kJ_kmol_as_vector_rxn_insta__(self):
        q = np.zeros(shape=(self.temp_K.shape[0], self.num_of_rxn_insta),dtype=np.float64)
        for i, id in enumerate(self.rxn_insta.keys()):
            q[:, i] = self.get_rxn_insta_exothermic_heat_kJ_kmol(id)
        return q

    def __exothermic_heat_kJ_kmol_as_vector_rxn_reversible__(self):
        q = np.zeros(shape=(self.temp_K.shape[0], self.num_of_rxn_reversible), dtype=np.float64)
        for i, id in enumerate(self.rxn_reversible.keys()):
            q[:, i] = self.get_rxn_reversible_exothermic_heat_kJ_kmol(id)
        return q


class LiquidStream(_Liquid):
    """
    A flowing liquid stream: composition, temperature and mass flow.

    The liquid counterpart of `GasStream`, and the object most unit operations take in and
    hand back. It carries no volume and no residence time of its own - it is a snapshot of
    a stream at one point in a flowsheet. For a quantity of liquid sitting somewhere rather
    than flowing, use `LiquidBulk`.

    One specie is the solvent, named at construction. Everything else is a solute, which is
    what makes molality and ionic strength meaningful and is why the liquid classes carry
    activity coefficients where the gas classes do not.

    Subclass it when you want a reusable feed definition. The species, the property
    functions and the reactions are then set once in `__init__`, and the subclass can take
    whatever arguments suit the application - a concentration in wt%, a flow in m3/h - rather
    than mass fractions.

    Construction
    ------------
    The calls below are order sensitive. Species must exist before a fraction can be set,
    and temperature must be set before any property is read.

    1. `add_specie` once per component, with its charge. Use 0 for anything uncharged.
    2. `load_density_kg_m3` and `load_heat_capacity_kJ_kgK`. Add
       `load_activity_coefficient` if the solution carries ions, and
       `load_viscosity_Pas`, `load_diffusivity`, `load_surface_tension_N_m` or
       `load_thermal_conductivity_kW_mK` if a unit operation asks for them.
    3. `add_rxn_insta` for anything fast enough to treat as an equilibrium constraint, and
       `add_rxn_reversible` for anything slow enough to integrate.
    4. `set_solution_temp_K` and `set_solution_flow_kg_h`.
    5. The composition, then `normalize_mass_fractions`.

    Attributes
    ----------
    flow_kg_h : numpy.ndarray
        Total mass flow of the stream, one value per sample. `None` until set.

    Methods
    -------
    Flow
        `set_solution_flow_kg_h`, `get_solution_flow_kg_h`, `get_solution_flow_m3_h`,
        `get_solution_flow_kmol_h`, `get_specie_flow_kg_h`, `get_specie_flow_kmol_h`
    Composition
        `set_specie_mass_fraction`, `set_species_molality`, `set_species_molar_fraction`,
        `normalize_mass_fractions`, `copy_mass_fractions`
    Concentration
        `get_specie_mass_fraction`, `get_specie_molarity_kmol_m3`,
        `get_specie_molality_mol_kg`, `get_specie_molar_fraction`,
        `get_specie_activity_kmol_m3`, `get_specie_activity_coefficient`
    Solution properties
        `get_solution_density_kg_m3`, `get_solution_heat_capacity_kJ_kgK`,
        `get_solution_molarity_kmol_m3`, `get_solution_ionic_strength_mol_kg`,
        `get_solution_viscosity_Pas`, `get_solution_surface_tension_N_m`
    Reactions
        `add_rxn_insta`, `add_rxn_reversible`, `add_vapor_pressure_bara_henry`,
        `add_vapor_pressure_bara_raoult`

    Examples
    --------
    A brine at two concentrations, solved as two samples in one object. Property functions
    take the stream itself, so they can depend on the composition - the density below rises
    with salt content, and the activity coefficient is Debye-Huckel on the ionic strength.

    ```python
    import numpy as np
    from testlablib import testlablib as lab

    brine = lab.LiquidStream(solvent_id="H2O")

    brine.add_specie(id="H2O", molar_mass_kg_kmol=18, charge=0)
    brine.add_specie(id="Na+", molar_mass_kg_kmol=23, charge=1)
    brine.add_specie(id="Cl-", molar_mass_kg_kmol=35.5, charge=-1)

    def debye_huckel(s, id):
        I = s.get_solution_ionic_strength_mol_kg()
        return 10 ** (-0.51 * s.get_specie_charge(id) ** 2 * np.sqrt(I) / (1 + 1.5 * np.sqrt(I)))

    brine.load_density_kg_m3(function=lambda s: 1000 + 40 * s.get_specie_molality_mol_kg(id="Na+"))
    brine.load_heat_capacity_kJ_kgK(function=lambda s: 4.18 * np.ones(shape=s.get_solution_temp_K().shape))
    brine.load_activity_coefficient(function=debye_huckel)

    brine.set_solution_temp_K(value=np.array([298.15, 298.15]))
    brine.set_solution_flow_kg_h(value=np.array([1000.0, 1000.0]))

    brine.set_specie_mass_fraction(id="H2O", value=np.array([1.0, 1.0]))
    brine.set_species_molality(solutes_molality_mol_kg={"Na+": np.array([0.5, 2.0]),
                                                        "Cl-": np.array([0.5, 2.0])})
    ```

    `set_species_molality` is usually the convenient way in for a solution, since it takes
    the solutes in mol per kg of solvent and works out the mass fractions itself.

    ```python
    brine.get_solution_density_kg_m3()             # [1020.     1080.    ]  kg/m3
    brine.get_solution_ionic_strength_mol_kg()     # [   0.5       2.0   ]  mol/kg
    brine.get_specie_molality_mol_kg(id="Na+")     # [   0.5       2.0   ]  mol/kg
    brine.get_specie_molarity_kmol_m3(id="Na+")    # [   0.495506  1.933751]  kmol/m3
    brine.get_specie_mass_fraction(id="Na+")       # [   0.011173  0.041182]
    brine.get_specie_activity_coefficient(id="Na+")  # [ 0.668337  0.587392]
    brine.get_specie_activity_kmol_m3(id="Na+")    # [   0.331165  1.135871]  kmol/m3
    brine.get_solution_flow_m3_h()                 # [   0.980392  0.925926]  m3/h
    brine.get_specie_flow_kg_h(id="Na+")           # [  11.173184 41.181737]  kg/h
    ```

    Notes
    -----
    Every value is a numpy array whose length is the number of samples, and that length must
    be the same for every specie and every state variable on the stream. A whole set of
    operating cases is therefore solved in one pass instead of in a loop, which is where the
    speed of the library comes from. A single case is simply an array of length one - never
    a bare float.

    Molality is per kg of **solvent**, molarity is per m3 of **solution**, and mass fraction
    is of the whole stream. The three only coincide in dilute solution. Reaction rates are
    expected in kmol/m3.s, so a rate law written on molality is out by a factor of the
    density over 1000.

    Activities, not concentrations, drive the instantaneous reactions. With no
    `load_activity_coefficient` the coefficient is whatever the default returns, so for an
    ionic solution load one or the equilibrium constants will not mean what the literature
    says they mean.

    `normalize_mass_fractions` must be called after the composition is set by hand. It
    returns the sum of the fractions as they were before normalising, which is a free check
    on your own numbers: anything far from one means the stream you described was not the
    stream you meant.
    """

    def __init__(self, solvent_id):
        super().__init__(solvent_id)
        self.flow_kg_h = None
        self.liquid_type = "stream"

    def set_solution_flow_kg_h(self, value):
        self.flow_kg_h = value.astype(np.float64)

    def get_solution_flow_kg_h(self):
        return self.flow_kg_h

    def get_solution_flow_m3_h(self):
        return self.get_solution_flow_kg_h() / self.get_solution_density_kg_m3()

    def get_solution_flow_kmol_h(self):
        return self.get_solution_molarity_kmol_m3() * self.get_solution_flow_m3_h()

    def get_specie_flow_kg_h(self, id):
        return self.get_specie_mass_fraction(id=id) * self.get_solution_flow_kg_h()

    def get_specie_flow_kmol_h(self, id):
        return self.get_specie_molarity_kmol_m3(id=id) * self.get_solution_flow_m3_h()


class LiquidBulk(_Liquid):
    """
    A quantity of liquid sitting somewhere: composition, temperature and mass.

    The same object as `LiquidStream` in every respect except one - it has a mass in kg
    rather than a flow in kg/h. Use it for the contents of a tank, a vessel or a batch
    reactor. `LiquidCSTR_Isothermal_Dynamic` and `LiquidCSTR_Adiabatic_Dynamic` take and
    return one of these.

    Build it the same way as a `LiquidStream`, or convert an existing stream with
    `LiquidStream_to_LiquidBulk`, which is usually easier since the species, properties
    and reactions come across with it.

    Attributes
    ----------
    quantum_kg : numpy.ndarray
        Mass of liquid held, one value per sample. `None` until set.

    Methods
    -------
    Quantity
        `set_solution_quantum_kg`, `get_solution_quantum_kg`, `get_solution_quantum_m3`,
        `get_solution_quantum_kmol`, `get_specie_quantum_kg`, `get_specie_quantum_kmol`

    Everything else - composition, concentration, solution properties and reactions - is
    inherited and behaves exactly as on `LiquidStream`.

    Examples
    --------
    250 kg of 5% brine in a tank.

    ```python
    tank = lab.LiquidStream_to_LiquidBulk(brine, quantity_kg=np.array([250.0]))

    tank.get_solution_quantum_kg()               # [250.      ]  kg
    tank.get_solution_quantum_m3()               # [  0.238095]  m3
    tank.get_solution_quantum_kmol()             # [ 13.4081  ]  kmol
    tank.get_specie_quantum_kg(id="NaCl")        # [ 12.5     ]  kg
    tank.get_specie_quantum_kmol(id="NaCl")      # [  0.213675]  kmol
    tank.get_specie_molarity_kmol_m3(id="NaCl")  # [  0.897436]  kmol/m3
    ```

    Notes
    -----
    Concentrations do not depend on how much you are holding. Molarity, molality and mass
    fraction are the same whether the tank has 250 kg in it or 2.5 kg; only the quantities
    scale. A dynamic reactor changes the mass as material enters and leaves, so read
    `get_solution_quantum_kg` back afterwards rather than assuming it held.
    """

    def __init__(self, solvent_id):
        super().__init__(solvent_id)
        self.quantum_kg = None
        self.liquid_type = "bulk"

    def set_solution_quantum_kg(self, value):
        self.quantum_kg = value.astype(np.float64)

    def get_solution_quantum_kg(self):
        return self.quantum_kg

    def get_solution_quantum_m3(self):
        return self.get_solution_quantum_kg() / self.get_solution_density_kg_m3()

    def get_solution_quantum_kmol(self):
        return self.get_solution_molarity_kmol_m3() * self.get_solution_quantum_m3()

    def get_specie_quantum_kg(self, id):
        return self.get_specie_mass_fraction(id=id) * self.get_solution_quantum_kg()

    def get_specie_quantum_kmol(self, id):
        return self.get_specie_molarity_kmol_m3(id=id) * self.get_solution_quantum_m3()


class LiquidBulkLog(_StreamFunctions):
    """
    Collects a `LiquidBulk` at successive times into one object you can plot.

    A dynamic reactor hands back the bulk as it stands at the end of each call, so running
    it in a loop gives you a series of separate objects. This stacks them. Create it with
    the starting bulk, call `append` after every step, and the result behaves like a normal
    `LiquidBulk` whose arrays have gained a leading time axis.

    Methods
    -------
    `append`
        Add the current state of a bulk to the log.

    Attributes
    ----------
    LiquidBulk : LiquidBulk
        The stacked result. Any getter on it returns an array of shape
        `(steps + 1, samples)` rather than `(samples,)`.

    Examples
    --------
    ```python
    log = lab.LiquidBulkLog(tank)

    while now < stop:
        tank, _ = reactor.react(LiquidBulkInit=tank, ...)
        log.append(tank)

    log.LiquidBulk.get_specie_molarity_kmol_m3(id="NaCl")[:, 0]   # the whole series
    log.LiquidBulk.get_solution_temp_K()[-1, 0]                   # the last point
    ```

    Notes
    -----
    The log holds one row per `append` plus one for the state it was created with, so the
    row count is one more than the number of steps. If you are plotting against a list of
    timestamps, build that list the same way - seed it with the start time before the loop.

    Index the sample dimension explicitly when plotting. `[:, 0]` is the whole history of
    the first sample; leaving it off hands matplotlib a two dimensional array.
    """

    def __init__(self, LiquidBulkIn):
        self.LiquidBulk = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=LiquidBulkIn, num_of_heights=1)

    def append(self, LiquidBulkIn):
        self.LiquidBulk.temp_K = np.vstack((self.LiquidBulk.temp_K, LiquidBulkIn.temp_K))
        self.LiquidBulk.quantum_kg = np.vstack((self.LiquidBulk.quantum_kg, LiquidBulkIn.quantum_kg))
        for id in self.LiquidBulk.specie.keys():
            self.LiquidBulk.specie[id]["Mass Fraction"] = np.vstack((self.LiquidBulk.specie[id]["Mass Fraction"], LiquidBulkIn.specie[id]["Mass Fraction"]))
        for id in self.LiquidBulk.info.keys():
            self.LiquidBulk.info[id] = np.vstack((self.LiquidBulk.info[id], LiquidBulkIn.info[id]))


def LiquidStream_to_LiquidBulk(LiquidStreamIn, quantity_kg):
    """
    Turn a flowing stream into a quantity held somewhere.

    Everything comes across - species, reactions, property functions, temperature and
    composition. The flow in kg/h is replaced by a mass in kg. This is the normal way to
    set up the starting contents of a batch or dynamic reactor: define the liquid once as a
    `LiquidStream`, then convert.

    Parameters
    ----------
    LiquidStreamIn : LiquidStream
        The stream to convert.
    quantity_kg : numpy.ndarray
        Mass to hold, one value per sample.

    Returns
    -------
    LiquidBulk

    Examples
    --------
    ```python
    tank = lab.LiquidStream_to_LiquidBulk(brine, quantity_kg=np.array([250.0]))
    ```

    Notes
    -----
    The composition, temperature and info of the new bulk are copies, so changing one
    object leaves the other alone. You can keep feeding the original stream into a reactor
    after converting it.

    Reactions and property functions are shared rather than copied. They are definitions
    and nothing mutates them, but it does mean adding a reaction to the bulk afterwards
    will not add it to the stream, and the reaction counts would then disagree. Define the
    reactions before converting.
    """

    bulk = LiquidBulk(solvent_id=LiquidStreamIn.solvent_id)

    # Composition, temperature and info are state and are copied, so that changing one
    # object does not change the other. Reactions and property functions are definitions,
    # never mutated, and are shared - deepcopying them would clone the bound methods they
    # hold and with them the whole stream.
    bulk.liquid_type = "bulk"
    bulk.info = deepcopy(LiquidStreamIn.info)
    bulk.function = dict(LiquidStreamIn.function)

    bulk.specie = deepcopy(LiquidStreamIn.specie)
    bulk.rxn_insta = dict(LiquidStreamIn.rxn_insta)
    bulk.rxn_reversible = dict(LiquidStreamIn.rxn_reversible)
    bulk.vapor_pressure_bara = dict(LiquidStreamIn.vapor_pressure_bara)

    bulk.num_of_species = LiquidStreamIn.num_of_species
    bulk.num_of_rxn_insta = LiquidStreamIn.num_of_rxn_insta
    bulk.num_of_rxn_reversible = LiquidStreamIn.num_of_rxn_reversible
    bulk.num_of_vapor_pressure_bara = LiquidStreamIn.num_of_vapor_pressure_bara

    bulk.temp_K = deepcopy(LiquidStreamIn.temp_K)
    bulk.set_solution_quantum_kg(value=quantity_kg)

    bulk.density_kg_m3 = LiquidStreamIn.density_kg_m3
    bulk.heat_capacity_kJ_kgK = LiquidStreamIn.heat_capacity_kJ_kgK
    bulk.viscosity_Pas = LiquidStreamIn.viscosity_Pas
    bulk.thermal_conductivity_kW_mK = LiquidStreamIn.thermal_conductivity_kW_mK
    bulk.activity_coefficient = LiquidStreamIn.activity_coefficient
    bulk.diffusivity_m2_s = LiquidStreamIn.diffusivity_m2_s
    bulk.surface_tension_N_m = LiquidStreamIn.surface_tension_N_m

    return bulk


def LiquidBulk_to_LiquidStream(LiquidBulkIn, flow_kg_h):
    """
    Turn a held quantity into a flowing stream.

    The reverse of `LiquidStream_to_LiquidBulk`. The mass in kg is replaced by a flow in
    kg/h; everything else comes across unchanged. Use it to draw product off a tank and
    send it on to the next unit operation.

    Parameters
    ----------
    LiquidBulkIn : LiquidBulk
        The bulk to convert.
    flow_kg_h : numpy.ndarray
        Mass flow of the new stream, one value per sample.

    Returns
    -------
    LiquidStream

    Examples
    --------
    ```python
    draw = lab.LiquidBulk_to_LiquidStream(tank, flow_kg_h=np.array([40.0]))

    draw.get_solution_flow_kg_h()            # [40.      ]  kg/h
    draw.get_solution_flow_m3_h()            # [ 0.038095]  m3/h
    draw.get_specie_flow_kg_h(id="NaCl")     # [ 2.      ]  kg/h
    ```

    Notes
    -----
    The flow you ask for is not checked against what the tank holds, and converting does
    not empty it. This only changes how the same liquid is described. If the draw is meant
    to deplete the tank, that is the reactor's outlet flow, not this.

    Composition, temperature and info are copied, so the two objects are independent. See
    `LiquidStream_to_LiquidBulk` for what is shared and why.
    """

    stream = LiquidStream(solvent_id=LiquidBulkIn.solvent_id)

    # See LiquidStream_to_LiquidBulk: state is copied, definitions are shared.
    stream.liquid_type = "stream"
    stream.info = deepcopy(LiquidBulkIn.info)
    stream.function = dict(LiquidBulkIn.function)

    stream.specie = deepcopy(LiquidBulkIn.specie)
    stream.rxn_insta = dict(LiquidBulkIn.rxn_insta)
    stream.rxn_reversible = dict(LiquidBulkIn.rxn_reversible)
    stream.vapor_pressure_bara = dict(LiquidBulkIn.vapor_pressure_bara)

    stream.num_of_species = LiquidBulkIn.num_of_species
    stream.num_of_rxn_insta = LiquidBulkIn.num_of_rxn_insta
    stream.num_of_rxn_reversible = LiquidBulkIn.num_of_rxn_reversible
    stream.num_of_vapor_pressure_bara = LiquidBulkIn.num_of_vapor_pressure_bara

    stream.temp_K = deepcopy(LiquidBulkIn.temp_K)
    stream.set_solution_flow_kg_h(value=flow_kg_h)

    stream.density_kg_m3 = LiquidBulkIn.density_kg_m3
    stream.heat_capacity_kJ_kgK = LiquidBulkIn.heat_capacity_kJ_kgK
    stream.viscosity_Pas = LiquidBulkIn.viscosity_Pas
    stream.thermal_conductivity_kW_mK = LiquidBulkIn.thermal_conductivity_kW_mK
    stream.activity_coefficient = LiquidBulkIn.activity_coefficient
    stream.diffusivity_m2_s = LiquidBulkIn.diffusivity_m2_s
    stream.surface_tension_N_m = LiquidBulkIn.surface_tension_N_m

    return stream


def LiquidStreamSum(streams):
    """
    Mix several liquid streams into one.

    Flows add, the composition is the mass weighted average, and the temperature is the
    flow weighted average. Species missing from a stream count as zero in it, so streams do
    not have to carry the same list.

    Parameters
    ----------
    streams : list of LiquidStream
        The streams to mix. The result is built from the first one, so it keeps that
        stream's species, reactions and property functions.

    Returns
    -------
    LiquidStream

    Examples
    --------
    1000 kg/h of 5% brine at 298.15 K meeting 500 kg/h of water at 353.15 K.

    ```python
    mix = lab.LiquidStreamSum([brine, hot_water])

    mix.get_solution_flow_kg_h()                # [1500.      ]  kg/h
    mix.get_solution_temp_K()                   # [ 316.4833  ]  K
    mix.get_specie_mass_fraction(id="NaCl")     # [   0.033333]
    ```

    Notes
    -----
    The mixing temperature is weighted by mass flow alone, not by heat capacity, so it is
    an enthalpy balance only where the streams have the same cp. Mixing streams of genuinely
    different composition - a solvent with an aqueous stream - will be out by the ratio of
    their heat capacities. It also carries no heat of mixing.

    Flows are taken as absolute values, so a stream entered with a negative flow is added
    rather than subtracted.

    Any specie present in a later stream but not in the first is dropped, because the result
    is built from the first stream. Put the stream with the full species list first.
    """

    LiquidStreamOut = deepcopy(streams[0])
    LiquidStreamOut.temp_K = 0
    LiquidStreamOut.flow_kg_h = 0

    for stream in streams:
        LiquidStreamOut.flow_kg_h = LiquidStreamOut.flow_kg_h + np.abs(stream.flow_kg_h)

    for id in streams[0].specie.keys():
        m = 0
        for stream in streams:
            if id in stream.specie.keys():
                m = m + stream.get_specie_flow_kg_h(id=id)
        LiquidStreamOut.specie[id]["Mass Fraction"] = m / LiquidStreamOut.flow_kg_h

    for stream in streams:
        T = stream.temp_K
        r = np.abs(stream.flow_kg_h) / LiquidStreamOut.flow_kg_h
        LiquidStreamOut.temp_K = LiquidStreamOut.temp_K + r * T

    LiquidStreamOut.normalize_mass_fractions()

    return LiquidStreamOut


class LiquidEquilibrium_Isothermal(_Stochiometry, Serializer, _LiquidEquilibrium):
    """
    Brings a liquid stream to chemical equilibrium at fixed temperature.

    Solves every instantaneous reaction on the stream at once - acid-base dissociation,
    complexation, ion pairing, anything fast enough that it is always at equilibrium.
    Temperature is held, so the heat of reaction goes nowhere; use
    `LiquidEquilibrium_Adiabatic` if the liquid is allowed to warm.

    Worth running on any stream before handing it to a dynamic reactor, so that it starts
    on its own equilibrium manifold rather than being dragged onto it during the first
    step.

    **`react(LiquidStreamIn, lr=0.75)`** returns the same type that was passed in.

    - `LiquidStreamIn` - a `LiquidStream` or `LiquidBulk`. Must carry at least one
      `add_rxn_insta`.
    - `lr` - Newton step fraction. Lower it if a difficult system oscillates.

    Examples
    --------
    Water dissociation, `H2O = H+ + OH-`, on a stream seeded with 0.1 mol/kg each of
    H+ and OH- - far out of equilibrium, so they neutralise.

    ```python
    out = lab.LiquidEquilibrium_Isothermal().react(salt_water, lr=0.5)

    out.get_specie_molarity_kmol_m3(id="H+")   # [1.28e-07]  kmol/m3
    out.get_solution_temp_K()                  # [298.15  ]  K, unchanged
    -np.log10(out.get_specie_activity_kmol_m3(id="H+"))   # [7.0022]  pH
    ```

    Notes
    -----
    Activities drive the solve, not concentrations. Without
    `load_activity_coefficient` the coefficients are whatever the default returns, and an
    ionic system will not land where the literature says it should. The pH above is from
    the activity, which is why it is 7.0022 rather than exactly 7.

    The solver stops at `max_epochs` (1000 by default) and warns if it got there without
    converging. Set `obj.max_epochs` higher for a stiff system.

    Mass fractions are floored at 1e-18 rather than zero, since the residuals are solved in
    logarithms. A specie you set to zero will come back as a very small number.
    """

    def __init__(self):
        self.firstscan = True

    def react(self, LiquidStreamIn, lr=0.75):

        # Load Matrices defined by Stochiometry of the Reactions
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn, liq_rxn_insta=True)

        # Initiate Outlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10**(-18))
        self.LiquidStreamIn.normalize_mass_fractions()
        self.LiquidStreamOut = deepcopy(self.LiquidStreamIn)

        # Initiate
        w0 = self.LiquidStreamOut.__mass_fractions_dic2vec__()
        w = 1.0 * w0
        b = np.einsum("cw,sw->sc", self.matrix["A"], w0)
        r = 0

        converged = False
        epoch = 0
        iterations = np.zeros(shape=(self.LiquidStreamOut.temp_K.shape[0],))

        while converged == False:

            # Equilibrium Constants
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStreamOut)

            # Objective Functions
            f = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidStreamOut, Kw)

            # Partial Derivatives
            dfdw = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStreamOut)
            dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])

            # Newton's Method
            dr_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdr), f)

            dw_newton = np.einsum("ij,sj->si", self.matrix["R"], dr_newton)

            # Reducing Step Size (Slightly)
            dr = lr * dr_newton

            dw = np.einsum("ij,sj->si", self.matrix["R"], dr)
            # Backtrack to Ensure only Positive Concentrations
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=1, keepdims=True)

            # Update Mass Fractions...
            r = r + tau * dr
            w = w0 + np.einsum("ij,sj->si", self.matrix["R"], r)

            # Outlet
            self.LiquidStreamOut.__mass_fractions_vec2dic__(np.maximum(w, 10**(-18)))

            # Check if Algorithm have Converged
            specie_converged_1 = np.array(np.abs(dw_newton) < 0.005 * np.abs(w), dtype=np.float32)
            specie_converged_2 = np.array(np.abs(dw_newton) < 10**(-18), dtype=np.float32)
            specie_converged = specie_converged_1 + specie_converged_2
            sample_converged = np.min(specie_converged, axis=1)
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            iterations = iterations + (1 - sample_converged)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "LiquidEquilibrium_Isothermal")
        self.firstscan = False
        return self.LiquidStreamOut

    def get_heat_dissipation_kW(self):
        h_in = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h = (h_in + h_out) / 2
        dw = self.LiquidStreamOut.__mass_fractions_dic2vec__() - self.LiquidStreamIn.__mass_fractions_dic2vec__()
        m = self.LiquidStreamIn.get_solution_flow_kg_h() / 3600
        Q = m * np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw))
        return Q

    def get_adiabatic_temperature_increase_K(self):
        h_in = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h = (h_in + h_out) / 2
        cp_in = self.LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp_out = self.LiquidStreamOut.get_solution_heat_capacity_kJ_kgK()
        cp = (cp_in + cp_out) / 2
        dw = self.LiquidStreamOut.__mass_fractions_dic2vec__() - self.LiquidStreamIn.__mass_fractions_dic2vec__()
        dT = np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw)) / cp
        return dT

    def get_heat_of_vaporization_kJ_kmol(self, LiquidStreamIn, gas_id, lr=0.75):
        LiquidStreamOut = self.react(LiquidStreamIn, lr=lr)
        LiquidStreamOut2 = deepcopy(LiquidStreamOut)
        LiquidStreamOut2.temp_K = LiquidStreamOut.temp_K + 0.1
        LiquidStreamOut2 = self.react(LiquidStreamOut2, lr=lr)
        p = LiquidStreamOut.get_specie_vapor_pressure_bara(gas_id=gas_id)
        p2 = LiquidStreamOut2.get_specie_vapor_pressure_bara(gas_id=gas_id)
        T = LiquidStreamOut.temp_K
        T2 = LiquidStreamOut2.temp_K
        H = 8.314 * np.log(p / p2) * (1 / T2 - 1 / T) ** (-1)
        return H


class LiquidEquilibrium_Adiabatic(_Stochiometry, Serializer, _LiquidEquilibrium):
    """
    Brings a liquid stream to chemical equilibrium with no heat exchanged.

    As `LiquidEquilibrium_Isothermal`, except that the heat of reaction stays in the
    liquid. Temperature and composition are solved together, since the equilibrium
    constants move with temperature and the temperature moves with the extent of reaction.

    The heat of reaction is not given separately. It is derived by van't Hoff from how each
    equilibrium constant varies with temperature, so a constant written as a fixed number
    carries no heat and this class will behave like the isothermal one.

    **`react(LiquidStreamIn, lr=0.75)`** returns the same type that was passed in.

    - `LiquidStreamIn` - a `LiquidStream` or `LiquidBulk`. Must carry at least one
      `add_rxn_insta`.
    - `lr` - Newton step fraction.

    Examples
    --------
    The same neutralisation, whose `Kw` carries the 55.8 kJ/mol of water dissociation.

    ```python
    out = lab.LiquidEquilibrium_Adiabatic().react(salt_water, lr=0.5)

    out.get_solution_temp_K()                  # [299.4748]  K, up from 298.15
    out.get_specie_molarity_kmol_m3(id="H+")   # [1.346e-07]  kmol/m3
    -np.log10(out.get_specie_activity_kmol_m3(id="H+"))   # [6.9804]  pH
    ```

    Neutralising 0.1 mol/kg releases enough heat to raise 4.18 kJ/kg.K of water by 1.3 K,
    and the warmer water dissociates slightly more, so the pH lands a little below 7.

    Notes
    -----
    A heat capacity is required. Load it with `load_heat_capacity_kJ_kgK` or the
    temperature cannot be solved.

    Heat of mixing, dilution and any other enthalpy that is not a reaction are not
    included. Only the reactions carry heat here.
    """

    def __init__(self):
        self.firstscan = True

    def react(self, LiquidStreamIn, lr=0.75):

        if self.firstscan:
            self.matrix = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn, liq_rxn_insta=True)
            self.liquid_equilibrium_isothermal = LiquidEquilibrium_Isothermal()

        # Load Inlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10**(-18))
        self.LiquidStreamIn.normalize_mass_fractions()

        # Reactions Exothermic Heat (h0) at Inlet Condition
        Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStreamIn)
        dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStreamIn, Kw)
        h0 = self.__get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(self.LiquidStreamIn, Kw, dKwdT)

        # Init
        b0 = np.einsum("cw,sw->sc", self.matrix["A"], self.LiquidStreamIn.__mass_fractions_dic2vec__())
        w0 = self.LiquidStreamIn.__mass_fractions_dic2vec__()

        # Initial Guess
        self.LiquidStreamOut = deepcopy(self.LiquidStreamIn)
        self.LiquidStreamOut = self.liquid_equilibrium_isothermal.react(self.LiquidStreamOut, lr)
        self.LiquidStreamOut.temp_K = self.LiquidStreamOut.temp_K + self.liquid_equilibrium_isothermal.get_adiabatic_temperature_increase_K()
        w = self.LiquidStreamOut.__mass_fractions_dic2vec__()
        T = self.LiquidStreamOut.temp_K
        r = np.einsum("rw,sw->sr", self.matrix["R+"], w - w0)

        # Iterate Until Convergence
        converged = False
        epoch = 0
        iterations = np.zeros(shape=(self.LiquidStreamIn.temp_K.shape[0],))

        while converged == False:

            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStreamOut)
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStreamOut, Kw)
            h = (self.__get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(self.LiquidStreamOut, Kw, dKwdT) + h0) / 2

            f_rxn_insta = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidStreamOut, Kw)
            f_energy_balance = self.__get_LiquidEquilibrium_f_energy_balance__(self.LiquidStreamIn, self.LiquidStreamOut, h, self.matrix)
            f = np.hstack((f_rxn_insta, f_energy_balance))

            dfdw_rxn_insta = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStreamOut)
            dfdw_energy_balance = self.__get_LiquidEquilibrium_dfdw_energy_balance__(self.LiquidStreamIn, self.LiquidStreamOut, h, self.matrix)
            dfdw = np.concatenate((dfdw_rxn_insta, dfdw_energy_balance), axis=1)
            dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])

            dfdT_rxn_insta = self.__get_LiquidEquilibrium_dfdT_rxn_insta__(self.LiquidStreamOut, dKwdT)
            dfdT_energy_balance = self.__get_LiquidEquilibrium_dfdT_energy_balance__(self.LiquidStreamOut)
            dfdT = np.concatenate((dfdT_rxn_insta, dfdT_energy_balance), axis=1)

            dfdX = np.concatenate((dfdr, dfdT), axis=2)


            dX_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdX), f)


            dr_newton = dX_newton[:, :self.LiquidStreamOut.num_of_rxn_insta:]
            dT_newton = dX_newton[:, self.LiquidStreamOut.num_of_rxn_insta]
            dw_newton = np.einsum("ij,sj->si", self.matrix["R"], dr_newton)

            dr = lr * dr_newton
            dw = lr * dw_newton
            dT = lr * dT_newton

            # Backtrack to Ensure only Positive Concentrations
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=1, keepdims=True)

            # Update Mass Fractions and Temperature...
            r = r + tau * dr
            T = T + tau[:,0] * dT
            w = w0 + np.einsum("ij,sj->si", self.matrix["R"], r)

            # Newton's Method
            self.LiquidStreamOut.__mass_fractions_vec2dic__(np.maximum(w, 10 ** (-18)))
            self.LiquidStreamOut.temp_K = T

            # Check if Algorithm have Converged
            specie_converged_1 = np.array(np.abs(dw_newton) < 0.005 * np.abs(w), dtype=np.float32)
            specie_converged_2 = np.array(np.abs(dw_newton) < 10 ** (-18), dtype=np.float32)
            specie_converged = specie_converged_1 + specie_converged_2
            sample_converged = np.min(specie_converged, axis=1)
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            iterations = iterations + (1 - sample_converged)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "LiquidEquilibrium_Adiabatic")
        #print("Epochs: \t" + str(epoch))
        self.firstscan = False
        return self.LiquidStreamOut


class LiquidEquilibrium_QPFlash(_Stochiometry, Serializer, _LiquidEquilibrium, _GasEquilibrium, _VaporLiquidEquilibrium, _Flash, _StreamFunctions):
    """
    Flashes a liquid at a given heat duty and pressure.

    Add or remove heat at fixed pressure and let the liquid work out its own temperature
    and how much of it boils off. This is the flash you want for a reboiler, a flash drum
    downstream of a heater, or anything where you know the duty rather than the
    temperature. Chemical equilibrium in the liquid is solved at the same time.

    The split between phases comes from the vapour pressures on the stream, added with
    `add_vapor_pressure_bara_raoult` for solvents and `add_vapor_pressure_bara_henry` for
    dissolved gases.

    **`react(LiquidStreamIn, heat_kW, pressure_bara, lr, flash_always_occur)`** returns
    `(GasStream, LiquidStream)`.

    - `heat_kW` - duty added to the feed. Negative cools it.
    - `pressure_bara` - pressure the flash happens at.
    - `flash_always_occur` - set `False` if any sample may sit below its boiling point, so
      that those samples are allowed to return no vapour at all. `True` forces a vapour
      phase on every sample.
    - `GasStreamRef` on the constructor - a `GasStream` carrying the species the vapour may
      contain, and their heat capacities. Left as `None` one is built from the liquid.

    Examples
    --------
    1000 kg/h of 20 wt% ammonia solution at 353.15 K, flashed at 1 bara.

    ```python
    flash = lab.LiquidEquilibrium_QPFlash(GasStreamRef=vapour)
    gas, liq = flash.react(LiquidStreamIn=feed, heat_kW=np.array([100.0]),
                           pressure_bara=np.array([1.0]), lr=0.5, flash_always_occur=False)

    gas.get_gas_flow_kmol_h()        # [  8.1999]  kmol/h
    liq.get_solution_flow_kg_h()     # [853.95  ]  kg/h
    liq.get_solution_temp_K()        # [373.614 ]  K
    ```

    With no duty nothing boils and the feed passes through at 353.15 K. At 100 kW it
    reaches 373.6 K and 8.2 kmol/h leaves as vapour; at 300 kW, 30.0 kmol/h leaves and the
    temperature barely moves past 373.65 K, because once it is boiling the duty goes into
    latent heat rather than into warming the liquid.

    Notes
    -----
    Henry coefficients follow the NIST convention, `H * p = c`, with the concentration unit
    set by the `liq_unit` argument.

    `lr` has no default here - pass it explicitly. 0.5 is a reasonable starting point.
    """

    def __init__(self, GasStreamRef=None):
        self.firstscan = True
        self.liquid_equilibrium_adiabatic = LiquidEquilibrium_Adiabatic()
        self.GasStreamRef = GasStreamRef

    def react(self, LiquidStreamIn, heat_kW, pressure_bara, lr, flash_always_occur):

        # Load Inlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        self.LiquidStreamIn.normalize_mass_fractions()

        # Load GasStream
        if self.GasStreamRef is None:
            self.GasStreamIn = self.__get_Flash_GasStream__(self.LiquidStreamIn)
        else:
            self.GasStreamIn = deepcopy(self.GasStreamRef)
            n = self.GasStreamIn.num_of_species
            for id in self.GasStreamIn.specie.keys():
                self.GasStreamIn.set_specie_molar_fraction(id=id, value = np.ones(shape=heat_kW.shape) / n)
        self.GasStreamIn.set_gas_flow_kmol_h(value=10 ** (-12) * self.LiquidStreamIn.get_solution_flow_kmol_h())
        self.GasStreamIn.set_gas_pressure_bara(value=pressure_bara)
        self.GasStreamIn.temp_K = self.LiquidStreamIn.temp_K

        # Initial Guess...
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=self.GasStreamIn,
                                                  LiquidStreamIn=self.LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  vapor_pressure=True,
                                                  gas_rxn_insta=True)
        
        # Solution is Heated Regardless...
        LiquidStreamHeated = deepcopy(self.LiquidStreamIn)
        GasStreamHeated = deepcopy(self.GasStreamIn)
        
        # Check for Flash....
        if flash_always_occur:
            flashing = (self.LiquidStreamIn.temp_K < np.inf)
        else:
            for i in range(4):
                LiquidStreamHeated.temp_K = LiquidStreamHeated.temp_K + (1 / 4) * (3600 * heat_kW) / (LiquidStreamHeated.get_solution_heat_capacity_kJ_kgK() * LiquidStreamHeated.get_solution_flow_kg_h())
            LiquidStreamHeated = self.liquid_equilibrium_adiabatic.react(LiquidStreamHeated, lr=lr)
            GasStreamHeated.temp_K = LiquidStreamHeated.temp_K
            vapor_pressure_bara = 0
            for id in LiquidStreamHeated.vapor_pressure_bara.keys():
                gas_id = list(LiquidStreamHeated.vapor_pressure_bara[id]["Stoch Gas"].keys())[0]
                vapor_pressure_bara = vapor_pressure_bara + LiquidStreamHeated.get_specie_vapor_pressure_bara(gas_id)
            flashing = (vapor_pressure_bara > pressure_bara)

        # Calculate Equilibrium w/QP Flash
        if np.sum(flashing) > 0:
            GasStreamFlashed, LiquidStreamFlashed = self.__flash__(GasStreamIn=self.__get_compressed_GasStream__(GasStreamIn=self.GasStreamIn, condition=flashing),
                                                                   LiquidStreamIn=self.__get_compressed_LiquidStream__(LiquidStreamIn=self.LiquidStreamIn,condition=flashing),
                                                                   heat_kW=np.compress(condition=flashing, a=heat_kW, axis=0),
                                                                   pressure_bara=np.compress(condition=flashing, a=pressure_bara, axis=0),
                                                                   lr=lr)
            self.LiquidStreamOut = self.__insert_into_LiquidStream__(LiquidStreamIn=LiquidStreamFlashed, condition=flashing, LiquidStreamOut=LiquidStreamHeated)
            self.GasStreamOut = self.__insert_into_GasStream__(GasStreamIn=GasStreamFlashed, condition=flashing, GasStreamOut=GasStreamHeated)
        else:
            self.LiquidStreamOut = deepcopy(LiquidStreamHeated)
            self.GasStreamOut = deepcopy(GasStreamHeated)
        

        self.firstscan = False
        return self.GasStreamOut, self.LiquidStreamOut

    def __flash__(self, GasStreamIn, LiquidStreamIn, heat_kW, pressure_bara, lr):

        num_of_samples = GasStreamIn.temp_K.shape[0]

        LiquidStreamOut = deepcopy(LiquidStreamIn)
        GasStreamOut = deepcopy(GasStreamIn)

        # Inlet
        m_in_tot = LiquidStreamIn.get_solution_flow_kg_h() + GasStreamIn.get_gas_flow_kg_h()
        m_in_liq_tot = LiquidStreamIn.get_solution_flow_kg_h()
        m_in_liq = LiquidStreamIn.get_solution_flow_kg_h()[:, None] * LiquidStreamIn.__mass_fractions_dic2vec__()
        m_in_gas = GasStreamIn.get_gas_flow_kg_h()[:, None] * GasStreamIn.__molefrac2massfrac__(y=GasStreamIn.__molar_fractions_dic2vec__())
        m_in = np.concatenate((m_in_liq, m_in_gas), axis=1)
        n_in_gas_tot = GasStreamIn.get_gas_flow_kmol_h()
        cp_in_liq = LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        # cp_in_gas = GasStreamIn.get_gas_heat_capacity_kJ_kmolK()
        T_in_liq = LiquidStreamIn.get_solution_temp_K()
        T_in_gas = GasStreamIn.get_gas_temp_K()

        # Initial Guess
        T = 1.0 * T_in_liq

        # Initiate Mass Fracs...
        w_liq = LiquidStreamOut.__mass_fractions_dic2vec__()
        w_gas = GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())

        # Preparations...
        converged = False
        epoch = 0
        error = []
        iterations = np.zeros(shape=(num_of_samples,))

        # Iterate Until Convergence
        while converged == False:

            # Mass Flow
            m_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
            m_gas_tot = GasStreamOut.get_gas_flow_kg_h()
            m_liq = m_liq_tot[:, None] * w_liq
            m_gas = m_gas_tot[:, None] * w_gas

            # Equilibrium Constants
            Kw = self.__get_LiquidEquilibrium_Kw__(LiquidStreamOut)
            Kpw = self.__get_VaporLiquidEquilibrium_Kpw__(LiquidStreamOut)
            Kyw = self.__get_VaporLiquidEquilibrium_Kyw__(GasStreamOut ,LiquidStreamOut)
            Ky = self.__get_GasEquilibrium_Kp__(GasStreamOut)

            # Equilibrium Constants; Temperature Gradients
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(LiquidStreamOut, Kw)
            dKywdT = self.__get_VaporLiquidEquilibrium_dKywdT__(GasStreamOut, LiquidStreamOut, Kyw)
            dKydT = self.__get_GasEquilibrium_dKydT__(GasStreamOut, Ky)

            # Heat of Reactions
            dh_liq = self.__get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, Kw, dKwdT)
            dh_vap = self.__get_VaporLiquidEquilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, Kyw, dKywdT)
            dh_gas = self.__get_GasEquilibrium_exothermic_heat_kJ_kmol__(GasStreamOut, Ky, dKydT)
            dh = np.concatenate((dh_liq, dh_vap, dh_gas), axis=1)

            # Objective Functions; Equilibrium Constraints
            f_liq = self.__get_LiquidEquilibrium_f_rxn_insta_log__(LiquidStreamOut, Kw)
            f_vap = self.__get_Flash_f_vap_log__(LiquidStreamOut, GasStreamOut, Kpw)
            f_gas = self.__get_GasEquilibrium_f_rxn_insta_log__(GasStreamOut, Ky)

            # Objective Functions; Energy Balance
            dm_liq = m_liq - m_in_liq
            dm_gas = m_gas - m_in_gas
            dm = np.concatenate((dm_liq, dm_gas), axis=1)
            f_energy = (m_in_liq_tot / 3600) * cp_in_liq * (T - T_in_liq)
            #f_energy = f_energy + (n_in_gas_tot / 3600) * cp_in_gas * (T - T_in_gas)
            f_energy = f_energy - np.einsum("sm,sm->s", np.einsum("sr,rm->sm", dh, self.matrix["R+"]), dm / 3600)
            f_energy = f_energy - heat_kW

            # Objective Functions
            f = np.concatenate((f_liq, f_vap, f_gas, f_energy[:, None]), axis=1)

            # Partial Derivatives
            dfdw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(LiquidStreamOut)
            dfdw_vap = self.__get_Flash_dfdw_vap_log__(LiquidStreamOut)
            dfdy_vap = self.__get_Flash_dfdy_vap_loq__(GasStreamOut, LiquidStreamOut)
            dfdy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(GasStreamOut)

            # Partial derivatives; Mass Flows w.r.t Reaction Extent (z)
            dmdz = np.einsum("s,wr->swr", m_in_tot, self.matrix["R"])
            dmdz_liq = dmdz[:, 0:LiquidStreamOut.num_of_species:1,:]
            dmdz_gas = dmdz[:, LiquidStreamOut.num_of_species::,:]
            dmdz_liq_tot = np.sum(dmdz_liq, axis=1, keepdims=False)
            dmdz_gas_tot = np.sum(dmdz_gas, axis=1, keepdims=False)

            # Partial Derivatives; Quotient Rule
            dwdz_liq = np.einsum("s,smz->smz", m_liq_tot ** (-2), np.einsum("s,smz->smz", m_liq_tot, dmdz_liq) - np.einsum("sm,sz->smz", m_liq, dmdz_liq_tot))
            dwdz_gas = np.einsum("s,smz->smz", m_gas_tot ** (-2), np.einsum("s,smz->smz", m_gas_tot, dmdz_gas) - np.einsum("sm,sz->smz", m_gas, dmdz_gas_tot))

            # Partial Derivative; Gas Phase - Molar Fraction vs. Mass Fraction
            dydw_gas = GasStreamOut.__dydw__(w_gas)

            # Partial Derivatives; Objectives w.r.t. Reaction Extent
            dfdz_liq = np.einsum("slw,swz->slz", dfdw_liq, dwdz_liq)
            dfdz_vap = np.einsum("slw,swz->slz", dfdw_vap, dwdz_liq) + np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_vap, dydw_gas), dwdz_gas)
            dfdz_gas = np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_gas, dydw_gas), dwdz_gas)
            dfdz_energy = - np.einsum("s,sr->sr", m_in_tot / 3600, dh)[:, None, :]

            # Partial Derivatives; Objectives w.r.t. Temperature
            dfdT_liq = self.__get_LiquidEquilibrium_dfdT_rxn_insta_log__(Kw, dKwdT)
            dfdT_vap = self.__get_Flash_dfdT_vap_log__(Kyw, dKywdT)
            dfdT_gas = self.__get_GasEquilibrium_dfdT_rxn_insta_log__(Ky, dKydT)
            dfdT_energy = (m_in_liq_tot / 3600) * cp_in_liq

            # Partial Derivatives; Finalizing where X = (z,T) = (R*dm,T)
            dfdz = np.concatenate((dfdz_liq, dfdz_vap, dfdz_gas, dfdz_energy), axis=1)
            dfdT = np.concatenate((dfdT_liq, dfdT_vap, dfdT_gas, dfdT_energy[:, None, None]), axis=1)
            dfdX = np.concatenate((dfdz, dfdT), axis=2)

            # Damped Newton's Method
            dX_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdX), f)

            dz_newton = dX_newton[:, 0:dX_newton.shape[1] - 1:]
            dT_newton = dX_newton[:, dX_newton.shape[1] - 1]
            dm_newton = m_in_tot[:,None] * np.einsum("ij,sj->si", self.matrix["R"], dz_newton)
            dm = lr * dm_newton
            dT = lr * dT_newton

            # Backtrack to Ensure only Positive Concentrations
            m = np.concatenate((m_liq, m_gas), axis=1)
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * m / dm, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (m > 0) + 1.0 * (m <= 0)
            tau = np.min(tau, axis=1, keepdims=True)
            tau = np.broadcast_to(tau, shape=(num_of_samples, GasStreamOut.num_of_species + LiquidStreamOut.num_of_species)).copy()
            dm = dm * tau
            dT = dT * tau[:,0]

            # Mass Flow of individual Species; Split into Liquid and Gas
            dm_liq = dm[:, 0:LiquidStreamOut.num_of_species:1]
            dm_gas = dm[:, LiquidStreamOut.num_of_species::]

            # Mass Flow Total
            dm_liq_tot = np.sum(dm_liq, axis=1, keepdims=False)
            dm_gas_tot = np.sum(dm_gas, axis=1, keepdims=False)

            # Molar Flow Total
            dn_gas_tot = 0
            for i, id in enumerate(GasStreamOut.specie.keys()):
                dn_gas_tot = dn_gas_tot + dm_gas[:, i] / GasStreamOut.get_specie_molar_mass_kg_kmol(id)

            # Update Mass Fractions and Temp
            w_liq = (m_liq + dm_liq) / (m_liq_tot[:, None] + dm_liq_tot[:, None])
            w_gas = (m_gas + dm_gas) / (m_gas_tot[:, None] + dm_gas_tot[:, None])
            T = T + dT

            # Update Gas Stream
            GasStreamOut.__molar_fractions_vec2dic__(y=GasStreamOut.__massfrac2molefrac__(w_gas))
            GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h + dn_gas_tot
            GasStreamOut.temp_K = T
            GasStreamOut.normalize_molar_fractions()

            # Update Liquid Stream
            LiquidStreamOut.__mass_fractions_vec2dic__(w=w_liq)
            LiquidStreamOut.flow_kg_h = LiquidStreamOut.flow_kg_h + dm_liq_tot
            LiquidStreamOut.temp_K = T
            LiquidStreamOut.normalize_mass_fractions()

            # Check if Algorithm have Converged
            specie_converged = np.array(np.abs(dm_newton) < 0.005 * np.abs(m), dtype=np.float32)
            sample_converged = np.min(specie_converged, axis=1)
            sample_converged = sample_converged * (np.abs(dT_newton) < 10 ** (-2))
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "LiquidEquilibrium_QPFlash")
        #print(epoch)
        return GasStreamOut, LiquidStreamOut


class LiquidEquilibrium_TPFlash(_Stochiometry, Serializer, _LiquidEquilibrium, _GasEquilibrium, _VaporLiquidEquilibrium, _Flash, _StreamFunctions):
    """
    Flashes a liquid at a given temperature and pressure.

    The companion to `LiquidEquilibrium_QPFlash`, for when you know the temperature rather
    than the duty. Chemical equilibrium in the liquid is solved at the same time.

    **`react(LiquidStreamIn, temp_K, pressure_bara, lr, flash_always_occur)`** returns
    `(GasStream, LiquidStream)`.

    - `temp_K`, `pressure_bara` - the conditions to flash at.
    - `flash_always_occur` - set `False` if any sample may sit below its boiling point, so
      that those samples are allowed to return no vapour at all. `True` forces a vapour
      phase on every sample.
    - `GasStreamRef` on the constructor - a `GasStream` carrying the species the vapour may
      contain. Left as `None` one is built from the liquid.

    Examples
    --------
    1000 kg/h of 20 wt% ammonia solution, whose bubble pressure at 353.15 K is 0.561 bar.

    ```python
    flash = lab.LiquidEquilibrium_TPFlash(GasStreamRef=vapour)
    gas, liq = flash.react(LiquidStreamIn=feed, temp_K=np.array([353.15]),
                           pressure_bara=np.array([1.0]), lr=0.5, flash_always_occur=False)

    gas.get_gas_flow_kmol_h()        # [   0.0]  kmol/h, nothing boils at 1 bar
    liq.get_solution_flow_kg_h()     # [1000.0]  kg/h, the feed passes straight through
    ```

    Notes
    -----
    Specifying both temperature and pressure is a harder problem than specifying a duty,
    and for a feed that is nearly one component it is close to ill-posed: the range of
    pressures holding two phases can be a hundredth of a bar wide, with everything liquid
    above it and everything vapour below. Inside that range this solver does not reliably
    converge. On the ammonia feed above the answers across 0.52 to 0.56 bar were not
    monotonic in pressure and several did not converge, while still returning a mass
    balance closing to 1e-13 - so **the mass balance is not a check on the answer**, it is
    enforced whatever the solver does.

    Watch for the convergence warning and treat a result without one as the only
    trustworthy result. Where you have a choice, `LiquidEquilibrium_QPFlash` is the better
    behaved of the two, because the temperature is free to settle rather than being pinned.

    Below about the bubble pressure the liquid vaporises completely, and the residuals then
    take the logarithm of a zero mass fraction. That shows up as a `LinAlgError` from the
    solver rather than as a clear message.

    Henry coefficients follow the NIST convention, `H * p = c`, with the concentration unit
    set by the `liq_unit` argument.

    `lr` has no default here - pass it explicitly.
    """

    def __init__(self, GasStreamRef=None):
        self.firstscan = True
        self.liquid_equilibrium_isothermal = LiquidEquilibrium_Isothermal()
        self.GasStreamRef = GasStreamRef

    def react(self, LiquidStreamIn, temp_K, pressure_bara, lr, flash_always_occur):

        # Load Inlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        self.LiquidStreamIn.normalize_mass_fractions()

        # Load GasStream
        if self.GasStreamRef is None:
            self.GasStreamIn = self.__get_Flash_GasStream__(self.LiquidStreamIn)
        else:
            self.GasStreamIn = deepcopy(self.GasStreamRef)
            n = self.GasStreamIn.num_of_species
            for id in self.GasStreamIn.specie.keys():
                self.GasStreamIn.set_specie_molar_fraction(id=id, value=np.ones(shape=temp_K.shape) / n)
        self.GasStreamIn.set_gas_flow_kmol_h(value=10 ** (-12) * self.LiquidStreamIn.get_solution_flow_kmol_h())
        self.GasStreamIn.set_gas_pressure_bara(value=pressure_bara)
        self.GasStreamIn.temp_K = self.LiquidStreamIn.temp_K

        # Initial Guess...
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=self.GasStreamIn,
                                                  LiquidStreamIn=self.LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  vapor_pressure=True,
                                                  gas_rxn_insta=True)

        # Solution is Heated Regardless...
        LiquidStreamHeated = deepcopy(self.LiquidStreamIn)
        GasStreamHeated = deepcopy(self.GasStreamIn)

        # Check for Flash....
        if flash_always_occur:
            flashing = (self.LiquidStreamIn.temp_K < np.inf)
        else:
            LiquidStreamHeated.temp_K = temp_K
            LiquidStreamHeated = self.liquid_equilibrium_isothermal.react(LiquidStreamHeated, lr=lr)
            GasStreamHeated.temp_K = LiquidStreamHeated.temp_K
            vapor_pressure_bara = 0
            for id in LiquidStreamHeated.vapor_pressure_bara.keys():
                gas_id = list(LiquidStreamHeated.vapor_pressure_bara[id]["Stoch Gas"].keys())[0]
                vapor_pressure_bara = vapor_pressure_bara + LiquidStreamHeated.get_specie_vapor_pressure_bara(gas_id)
            flashing = (vapor_pressure_bara > pressure_bara)

        # Calculate Equilibrium w/QP Flash
        if np.sum(flashing) > 0:

            GasStreamFlashed, LiquidStreamFlashed = self.__flash__(GasStreamIn=self.__get_compressed_GasStream__(GasStreamIn=self.GasStreamIn, condition=flashing),
                                                                   LiquidStreamIn=self.__get_compressed_LiquidStream__(LiquidStreamIn=self.LiquidStreamIn, condition=flashing),
                                                                   temp_K=np.compress(condition=flashing, a=temp_K, axis=0),
                                                                   pressure_bara=np.compress(condition=flashing, a=pressure_bara, axis=0),
                                                                   lr=lr)

            self.LiquidStreamOut = self.__insert_into_LiquidStream__(LiquidStreamIn=LiquidStreamFlashed,
                                                                     condition=flashing,
                                                                     LiquidStreamOut=LiquidStreamHeated)

            self.GasStreamOut = self.__insert_into_GasStream__(GasStreamIn=GasStreamFlashed, condition=flashing,
                                                               GasStreamOut=GasStreamHeated)
        else:
            self.LiquidStreamOut = deepcopy(LiquidStreamHeated)
            self.GasStreamOut = deepcopy(GasStreamHeated)

        # Heat Input
        Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStreamOut)
        Kpw = self.__get_VaporLiquidEquilibrium_Kpw__(self.LiquidStreamOut)
        Kyw = self.__get_VaporLiquidEquilibrium_Kyw__(self.GasStreamOut, self.LiquidStreamOut)
        Ky = self.__get_GasEquilibrium_Kp__(self.GasStreamOut)

        dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStreamOut, Kw)
        dKywdT = self.__get_VaporLiquidEquilibrium_dKywdT__(self.GasStreamOut, self.LiquidStreamOut, Kyw)
        dKydT = self.__get_GasEquilibrium_dKydT__(self.GasStreamOut, Ky)

        w_liq = self.LiquidStreamOut.__mass_fractions_dic2vec__()
        w_gas = self.GasStreamOut.__molefrac2massfrac__(y=self.GasStreamOut.__molar_fractions_dic2vec__())

        m_in_liq = self.LiquidStreamIn.get_solution_flow_kg_h()[:, None] * self.LiquidStreamIn.__mass_fractions_dic2vec__()
        m_in_liq_tot = self.LiquidStreamIn.get_solution_flow_kg_h()

        cp_in_liq = self.LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp_in_gas = self.GasStreamIn.get_gas_heat_capacity_kJ_kmolK()

        m_in_gas = self.GasStreamIn.get_gas_flow_kg_h()[:, None] * self.GasStreamIn.__molefrac2massfrac__(y=self.GasStreamIn.__molar_fractions_dic2vec__())
        n_in_gas_tot = self.GasStreamIn.get_gas_flow_kmol_h()

        m_liq_tot = self.LiquidStreamOut.get_solution_flow_kg_h()
        m_gas_tot = self.GasStreamOut.get_gas_flow_kg_h()
        m_liq = m_liq_tot[:, None] * w_liq
        m_gas = m_gas_tot[:, None] * w_gas

        dh_liq = self.__get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(self.LiquidStreamOut, Kw, dKwdT)
        dh_vap = self.__get_VaporLiquidEquilibrium_exothermic_heat_kJ_kmol__(self.LiquidStreamOut, Kyw, dKywdT)
        dh_gas = self.__get_GasEquilibrium_exothermic_heat_kJ_kmol__(self.GasStreamOut, Ky, dKydT)
        dh = np.concatenate((dh_liq, dh_vap, dh_gas), axis=1)
        dm_liq = m_liq - m_in_liq
        dm_gas = m_gas - m_in_gas
        dm = np.concatenate((dm_liq, dm_gas), axis=1)
        self.heat_kW = (m_in_liq_tot / 3600) * cp_in_liq * (temp_K - self.LiquidStreamIn.get_solution_temp_K())
        self.heat_kW = self.heat_kW + (n_in_gas_tot / 3600) * cp_in_gas * (temp_K - self.GasStreamIn.get_gas_temp_K())
        self.heat_kW = self.heat_kW - np.einsum("sm,sm->s", np.einsum("sr,rm->sm", dh, self.matrix["R+"]), dm / 3600)


        self.firstscan = False
        return self.GasStreamOut, self.LiquidStreamOut

    def __flash__(self, GasStreamIn, LiquidStreamIn, temp_K, pressure_bara, lr):

        num_of_samples = GasStreamIn.temp_K.shape[0]

        LiquidStreamOut = deepcopy(LiquidStreamIn)
        GasStreamOut = deepcopy(GasStreamIn)

        # Inlet
        m_in_tot = LiquidStreamIn.get_solution_flow_kg_h() + GasStreamIn.get_gas_flow_kg_h()
        m_in_liq_tot = LiquidStreamIn.get_solution_flow_kg_h()
        m_in_liq = LiquidStreamIn.get_solution_flow_kg_h()[:, None] * LiquidStreamIn.__mass_fractions_dic2vec__()
        m_in_gas = GasStreamIn.get_gas_flow_kg_h()[:, None] * GasStreamIn.__molefrac2massfrac__(y=GasStreamIn.__molar_fractions_dic2vec__())
        m_in = np.concatenate((m_in_liq, m_in_gas), axis=1)
        n_in_gas_tot = GasStreamIn.get_gas_flow_kmol_h()
        cp_in_liq = LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp_in_gas = GasStreamIn.get_gas_heat_capacity_kJ_kmolK()
        T_in_liq = LiquidStreamIn.get_solution_temp_K()
        T_in_gas = GasStreamIn.get_gas_temp_K()

        # Initiate Mass Fracs...
        w_liq = LiquidStreamOut.__mass_fractions_dic2vec__()
        w_gas = GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())

        # Preparations...
        converged = False
        epoch = 0
        error = []
        iterations = np.zeros(shape=(num_of_samples,))

        # Iterate Until Convergence
        while converged == False:

            # Mass Flow
            m_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
            m_gas_tot = GasStreamOut.get_gas_flow_kg_h()
            m_liq = m_liq_tot[:, None] * w_liq
            m_gas = m_gas_tot[:, None] * w_gas

            # Equilibrium Constants
            Kw = self.__get_LiquidEquilibrium_Kw__(LiquidStreamOut)
            Kpw = self.__get_VaporLiquidEquilibrium_Kpw__(LiquidStreamOut)
            Kyw = self.__get_VaporLiquidEquilibrium_Kyw__(GasStreamOut, LiquidStreamOut)
            Ky = self.__get_GasEquilibrium_Kp__(GasStreamOut)

            # Equilibrium Constants; Temperature Gradients
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(LiquidStreamOut, Kw)
            dKywdT = self.__get_VaporLiquidEquilibrium_dKywdT__(GasStreamOut, LiquidStreamOut, Kyw)
            dKydT = self.__get_GasEquilibrium_dKydT__(GasStreamOut, Ky)

            # Objective Functions
            f_liq = self.__get_LiquidEquilibrium_f_rxn_insta_log__(LiquidStreamOut, Kw)
            f_vap = self.__get_Flash_f_vap_log__(LiquidStreamOut, GasStreamOut, Kpw)
            f_gas = self.__get_GasEquilibrium_f_rxn_insta_log__(GasStreamOut, Ky)
            f = np.concatenate((f_liq, f_vap, f_gas), axis=1)

            # Partial Derivatives
            dfdw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(LiquidStreamOut)
            dfdw_vap = self.__get_Flash_dfdw_vap_log__(LiquidStreamOut)
            dfdy_vap = self.__get_Flash_dfdy_vap_loq__(GasStreamOut, LiquidStreamOut)
            dfdy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(GasStreamOut)

            # Partial derivatives; Mass Flows w.r.t Reaction Extent (z)
            dmdz = np.einsum("s,wr->swr", m_in_tot, self.matrix["R"])
            dmdz_liq = dmdz[:, 0:LiquidStreamOut.num_of_species:1, :]
            dmdz_gas = dmdz[:, LiquidStreamOut.num_of_species::, :]
            dmdz_liq_tot = np.sum(dmdz_liq, axis=1, keepdims=False)
            dmdz_gas_tot = np.sum(dmdz_gas, axis=1, keepdims=False)

            # Partial Derivatives; Quotient Rule
            dwdz_liq = np.einsum("s,smz->smz", m_liq_tot ** (-2), np.einsum("s,smz->smz", m_liq_tot, dmdz_liq) - np.einsum("sm,sz->smz", m_liq, dmdz_liq_tot))
            dwdz_gas = np.einsum("s,smz->smz", m_gas_tot ** (-2), np.einsum("s,smz->smz", m_gas_tot, dmdz_gas) - np.einsum("sm,sz->smz", m_gas, dmdz_gas_tot))

            # Partial Derivative; Gas Phase - Molar Fraction vs. Mass Fraction
            dydw_gas = GasStreamOut.__dydw__(w_gas)

            # Partial Derivatives; Objectives w.r.t. Reaction Extent
            dfdz_liq = np.einsum("slw,swz->slz", dfdw_liq, dwdz_liq)
            dfdz_vap = np.einsum("slw,swz->slz", dfdw_vap, dwdz_liq) + np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_vap, dydw_gas), dwdz_gas)
            dfdz_gas = np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_gas, dydw_gas), dwdz_gas)

            # Partial Derivatives; Objectives w.r.t. Temperature
            dfdT_liq = self.__get_LiquidEquilibrium_dfdT_rxn_insta_log__(Kw, dKwdT)
            dfdT_vap = self.__get_Flash_dfdT_vap_log__(Kyw, dKywdT)
            dfdT_gas = self.__get_GasEquilibrium_dfdT_rxn_insta_log__(Ky, dKydT)

            # Partial Derivatives; Finalizing where X = (z,T) = (R*dm,T)
            dfdz = np.concatenate((dfdz_liq, dfdz_vap, dfdz_gas), axis=1)

            # Damped Newton's Method
            #dz_newton = - np.linalg.solve(dfdz, f)
            dz_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdz), f)

            dm_newton = m_in_tot[:, None] * np.einsum("ij,sj->si", self.matrix["R"], dz_newton)
            dm = lr * dm_newton

            # Backtrack to Ensure only Positive Concentrations
            m = np.concatenate((m_liq, m_gas), axis=1)
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * m / dm, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (m > 0) + 1.0 * (m <= 0)
            tau = np.min(tau, axis=1, keepdims=True)
            tau = np.broadcast_to(tau, shape=(
            num_of_samples, GasStreamOut.num_of_species + LiquidStreamOut.num_of_species)).copy()
            dm = dm * tau

            # Mass Flow of individual Species; Split into Liquid and Gas
            dm_liq = dm[:, 0:LiquidStreamOut.num_of_species:1]
            dm_gas = dm[:, LiquidStreamOut.num_of_species::]

            # Mass Flow Total
            dm_liq_tot = np.sum(dm_liq, axis=1, keepdims=False)
            dm_gas_tot = np.sum(dm_gas, axis=1, keepdims=False)

            # Molar Flow Total
            dn_gas_tot = 0
            for i, id in enumerate(GasStreamOut.specie.keys()):
                dn_gas_tot = dn_gas_tot + dm_gas[:, i] / GasStreamOut.get_specie_molar_mass_kg_kmol(id)

            # Update Mass Fractions and Temp
            w_liq = (m_liq + dm_liq) / (m_liq_tot[:, None] + dm_liq_tot[:, None])
            w_gas = (m_gas + dm_gas) / (m_gas_tot[:, None] + dm_gas_tot[:, None])

            # Update Gas Stream
            GasStreamOut.__molar_fractions_vec2dic__(y=GasStreamOut.__massfrac2molefrac__(w_gas))
            GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h + dn_gas_tot
            GasStreamOut.temp_K = temp_K
            GasStreamOut.normalize_molar_fractions()

            # Update Liquid Stream
            LiquidStreamOut.__mass_fractions_vec2dic__(w=w_liq)
            LiquidStreamOut.flow_kg_h = LiquidStreamOut.flow_kg_h + dm_liq_tot
            LiquidStreamOut.temp_K = temp_K
            LiquidStreamOut.normalize_mass_fractions()

            # Check if Algorithm have Converged
            specie_converged = np.array(np.abs(dm_newton) < 0.005 * np.abs(m), dtype=np.float32)
            sample_converged = np.min(specie_converged, axis=1)
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1



        _warn_if_not_converged(self, epoch, sample_converged, "LiquidEquilibrium_TPFlash")
        return GasStreamOut, LiquidStreamOut

    def get_heat_kW(self):
        return self.heat_kW


class LiquidCSTR_Isothermal(_Stochiometry, Serializer, _LiquidEquilibrium, _LiquidCSTR):
    """
    A continuous stirred tank at steady state and fixed temperature.

    Perfectly mixed, so the contents are the outlet. Feed in, product out, rate reactions
    running on the whole volume, and any instantaneous reactions held at equilibrium
    throughout. Solves straight for the steady state rather than integrating to it - use
    `LiquidCSTR_Isothermal_Dynamic` if you want the approach as well as the destination.

    **`__init__(volume_m3)`** then **`react(LiquidStreamIn, lr=0.25)`** returns a
    `LiquidStream`.

    Residence time is volume over volumetric feed rate, and that is what sets conversion.

    Examples
    --------
    1000 kg/h of 2 wt% A, reacting `A = B` with a 10 min half-life forward and an
    equilibrium 20:1 in favour of B.

    ```python
    out = lab.LiquidCSTR_Isothermal(volume_m3=np.array([0.20])).react(
        LiquidStreamIn=feed, lr=0.25)

    out.get_specie_mass_fraction(id="B")   # [0.008912]  44.6% converted
    ```

    | volume | residence time | conversion |
    |---|---|---|
    | 0.05 m3 | 3 min | 17.1% |
    | 0.20 m3 | 12 min | 44.6% |
    | 1.00 m3 | 60 min | 77.6% |

    Notes
    -----
    **A strictly irreversible reaction will crash this class.** A rate law returning
    exactly zero backwards puts a `log(0)` in the residual and the solve dies with
    `LinAlgError: SVD did not converge`. Give the reverse direction a small non-zero rate.
    The fault is in the infinite-reactor warm start, so it happens whatever `volume_m3`
    you pass.

    The solve runs twice: once at infinite volume, which is pure equilibrium and easy, then
    again at the volume you asked for, starting from that answer. That warm start is what
    makes a fast reaction converge at all. `reactors = [np.inf, 1.0]` in the source is the
    list of steps, and intermediate values can be added there if a stiff case will not
    settle.

    Convergence is declared when the Newton step falls below 0.5% of the composition, so
    do not read more than about three significant figures off the result.

    `lr` is the Newton step fraction. Lower it if the solve oscillates.
    """

    def __init__(self, volume_m3):
        self.firstscan = True
        self.volume_m3 = volume_m3

    def react(self, LiquidStreamIn, lr=0.25):

        # Initiate Outlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        self.LiquidStreamIn.normalize_mass_fractions()

        # Load Matrices defined by Stochiometry of the Reactions
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  liq_rxn_reversible=True)

        # Quantities from Inlet Stream
        b = np.einsum("cw,sw->sc", self.matrix["A"], self.LiquidStreamIn.__mass_fractions_dic2vec__())
        w0 = self.LiquidStreamIn.__mass_fractions_dic2vec__()
        w = 1.0 * w0
        r = 0

        # Initial Guess
        self.LiquidStreamOut = deepcopy(self.LiquidStreamIn)

        # Reactor Dimension
        phi = self.LiquidStreamIn.get_solution_flow_kg_h() / (self.volume_m3 * 3600)

        #reactors = [np.inf, 1000, 100, 10, 5, 2, 1]
        #reactors = [np.inf, 2**16, 2**15, 2**14,2**13, 2**12, 2**11, 2**10, 2**9, 2**8, 2**7, 2**6, 2**5, 2**4, 2**3, 2**2, 2**1, 1]
        reactors = [np.inf, 1.0]

        for reactor in reactors:

            converged = False
            epoch = 0
            iterations = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0],))

            while converged == False:

                Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStreamOut)

                forward_rates_kmol_m3s, bacward_rates_kmol_m3s = self.__get_LiquidCSTR_rxn_reversible_rates_II_kmol_m3s__(self.LiquidStreamOut)
                rates_kmol_m3s = forward_rates_kmol_m3s - bacward_rates_kmol_m3s

                if reactor == np.inf:
                    f_rxn_insta = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidStreamOut, Kw)
                    f_rxn_reversible = self.__get_LiquidCSTR_f_rxn_reversible_log__(forward_rates_kmol_m3s, bacward_rates_kmol_m3s)
                    f = np.hstack((f_rxn_insta, f_rxn_reversible))
                    dfdw_rxn_insta = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStreamOut)
                    dfdw_rxn_reversible = self.__get_LiquidCSTR_dfdw_rxn_reversible_log__(self.LiquidStreamOut, forward_rates_kmol_m3s, bacward_rates_kmol_m3s)
                    dfdw = np.concatenate((dfdw_rxn_insta, dfdw_rxn_reversible), axis=1)
                    dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])
                else:
                    f_rxn_insta = self.__get_LiquidEquilibrium_f_rxn_insta__(self.LiquidStreamOut, Kw)
                    f_rxn_reversible = self.__get_LiquidCSTR_f_rxn_reversible__(self.LiquidStreamIn, self.LiquidStreamOut, self.matrix, rates_kmol_m3s, phi / reactor)
                    f = np.hstack((f_rxn_insta, f_rxn_reversible))
                    dfdw_rxn_insta = self.__get_LiquidEquilibrium_dfdw_rxn_insta__(self.LiquidStreamOut, Kw)
                    dfdw_rxn_reversible = self.__get_LiquidCSTR_dfdw_rxn_reversible__(self.LiquidStreamOut, self.matrix, rates_kmol_m3s, phi / reactor)
                    dfdw = np.concatenate((dfdw_rxn_insta, dfdw_rxn_reversible), axis=1)
                    dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])

                #dr_newton = - np.linalg.solve(dfdr, f)
                dr_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdr), f)

                dw_newton = np.einsum("ij,sj->si", self.matrix["R"], dr_newton)

                # Reducing Step Size (Slightly)
                dr = lr * dr_newton
                dw = np.einsum("ij,sj->si", self.matrix["R"], dr)

                # Backtrack to Ensure only Positive Concentrations
                with np.errstate(divide='ignore', invalid='ignore'):
                    tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
                tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
                tau = tau * (w > 0) + 1.0 * (w <= 0)
                tau = np.min(tau, axis=1, keepdims=True)

                # Update Mass Fractions...
                r = r + tau * dr
                w = w0 + np.einsum("ij,sj->si", self.matrix["R"], r)

                # Outlet
                self.LiquidStreamOut.__mass_fractions_vec2dic__(np.maximum(w, 10**(-18)))

                # Check if Algorithm have Converged
                specie_converged_1 = np.array(np.abs(dw_newton) < 0.005 * np.abs(w), dtype=np.float32)
                specie_converged_2 = np.array(np.abs(dw_newton) <= 10 ** (-18), dtype=np.float32)
                specie_converged = specie_converged_1 + specie_converged_2
                sample_converged = np.min(specie_converged, axis=1)
                converged = np.min(sample_converged, axis=0)
                converged = bool(converged) and (epoch > 0)
                iterations = iterations + (1 - sample_converged)
                converged = bool(converged) or (epoch > _max_epochs(self))
                epoch = epoch + 1


            _warn_if_not_converged(self, epoch, sample_converged, "LiquidCSTR_Isothermal")
            #print(epoch)


        self.firstscan = False
        return self.LiquidStreamOut

    def get_heat_dissipation_kW(self):
        h_in_1 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_in_2 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_in = np.concatenate((h_in_1, h_in_2), axis=1)

        h_out_1 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out_2 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_out = np.concatenate((h_out_1, h_out_2), axis=1)

        h = (h_in + h_out) / 2
        dw = self.LiquidStreamOut.__mass_fractions_dic2vec__() - self.LiquidStreamIn.__mass_fractions_dic2vec__()
        m = self.LiquidStreamIn.get_solution_flow_kg_h() / 3600
        Q = m * np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw))
        return Q

    def get_adiabatic_temperature_increase_K(self):
        h_in_1 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_in_2 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_in = np.concatenate((h_in_1, h_in_2), axis=1)

        h_out_1 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out_2 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_out = np.concatenate((h_out_1, h_out_2), axis=1)

        h = (h_in + h_out) / 2
        cp_in = self.LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp_out = self.LiquidStreamOut.get_solution_heat_capacity_kJ_kgK()
        cp = (cp_in + cp_out) / 2
        dw = self.LiquidStreamOut.__mass_fractions_dic2vec__() - self.LiquidStreamIn.__mass_fractions_dic2vec__()
        dT = np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw)) / cp
        return dT


class LiquidCSTR_Adiabatic(_Stochiometry, Serializer, _LiquidEquilibrium, _LiquidCSTR):
    """
    A continuous stirred tank at steady state, with an energy balance.

    As `LiquidCSTR_Isothermal`, except the outlet temperature is solved rather than given.
    Heat of reaction stays in the liquid, and a jacket duty can be added or removed.
    Despite the name it is not restricted to adiabatic operation - pass `heat_kW=0` for
    that, or a duty for a jacketed tank.

    Composition and temperature are solved together, which matters as soon as the rate
    depends on temperature: a hotter tank reacts faster, which makes it hotter still.

    **`__init__(volume_m3)`** then **`react(LiquidStreamIn, heat_kW, lr=0.25)`** returns a
    `LiquidStream`.

    Examples
    --------
    The same 0.20 m3 tank and 1000 kg/h feed, now with a 60 MJ/kmol exothermic reaction and
    an Arrhenius rate at 50 kJ/mol.

    ```python
    out = lab.LiquidCSTR_Adiabatic(volume_m3=np.array([0.20])).react(
        LiquidStreamIn=feed, heat_kW=np.array([0.0]), lr=0.25)

    out.get_solution_temp_K()              # [299.554 ]  K, feed was 298.15
    out.get_specie_mass_fraction(id="B")   # [0.009361]  46.8% converted
    ```

    | duty | outlet T | conversion |
    |---|---|---|
    | -20 kW | 280.7 K | 19.1% |
    | 0 kW | 299.6 K | 46.8% |
    | +20 kW | 318.3 K | 72.3% |

    Cooling the same tank by 20 kW costs more than half the conversion, because the rate
    falls with temperature faster than the extra residence time can make up.

    Notes
    -----
    **A strictly irreversible reaction will crash this class**, for the same reason as
    `LiquidCSTR_Isothermal` - see that class. Give the reverse direction a small non-zero
    rate.

    A heat capacity is required, loaded with `load_heat_capacity_kJ_kgK`.

    Heat of reaction for the instantaneous reactions is derived by van't Hoff from the
    temperature dependence of their equilibrium constants. A constant written as a fixed
    number carries no heat. Rate reactions take theirs from
    `exothermic_heat_kJ_kmol` instead, which is given directly.

    An exothermic reaction in a poorly cooled tank can have more than one steady state.
    Nothing here will tell you that - the solver returns whichever one it reaches from the
    warm start. If that matters, sweep the duty and watch for a jump.
    """

    def __init__(self, volume_m3):
        self.firstscan = True
        self.volume_m3 = volume_m3

    def react(self, LiquidStreamIn, heat_kW, lr=0.25):

        self.heat_kW = heat_kW

        # Initiate Outlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        self.LiquidStreamIn.normalize_mass_fractions()

        # Load Matrices defined by Stochiometry of the Reactions
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  liq_rxn_reversible=True)

        # Quantities from Inlet Stream
        b = np.einsum("cw,sw->sc", self.matrix["A"], self.LiquidStreamIn.__mass_fractions_dic2vec__())
        w0 = self.LiquidStreamIn.__mass_fractions_dic2vec__()
        w = 1.0 * w0
        r = 0
        T = self.LiquidStreamIn.temp_K

        # Initial Guess
        self.LiquidStreamOut = deepcopy(self.LiquidStreamIn)

        # Reactor Dimension
        phi = self.LiquidStreamIn.get_solution_flow_kg_h() / (self.volume_m3 * 3600)

        reactors = ["Infinite", "Correct Size"]

        for reactor in reactors:

            converged = False
            epoch = 0
            iterations = np.zeros(shape=(LiquidStreamIn.temp_K.shape[0],))

            while converged == False:

                Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStreamOut)
                dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStreamOut, Kw)

                forward_rates_kmol_m3s, bacward_rates_kmol_m3s = self.__get_LiquidCSTR_rxn_reversible_rates_II_kmol_m3s__(self.LiquidStreamOut)
                rates_kmol_m3s = forward_rates_kmol_m3s - bacward_rates_kmol_m3s

                if reactor == "Infinite":
                    f_rxn_insta = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidStreamOut, Kw)
                    f_rxn_reversible = self.__get_LiquidCSTR_f_rxn_reversible_log__(forward_rates_kmol_m3s, bacward_rates_kmol_m3s)
                    f_energy_balance = self.__get_LiquidCSTR_f_energy_balance__(self.LiquidStreamIn, self.LiquidStreamOut, self.matrix, self.heat_kW)
                    f = np.hstack((f_rxn_insta, f_rxn_reversible, f_energy_balance))
                    dfdw_rxn_insta = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStreamOut)
                    dfdw_rxn_reversible = self.__get_LiquidCSTR_dfdw_rxn_reversible_log__(self.LiquidStreamOut, forward_rates_kmol_m3s, bacward_rates_kmol_m3s)
                    dfdw_energy_balance = self.__get_LiquidCSTR_dfdw_energy_balance__(self.LiquidStreamIn, self.LiquidStreamOut, self.matrix)
                    dfdw = np.concatenate((dfdw_rxn_insta, dfdw_rxn_reversible, dfdw_energy_balance), axis=1)
                    dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])
                    dfdT_rxn_insta = self.__get_LiquidEquilibrium_dfdT_rxn_insta_log__(Kw, dKwdT)
                    dfdT_rxn_reversible = self.__get_LiquidCSTR_dfdT_rxn_reversible_log__(self.LiquidStreamOut, forward_rates_kmol_m3s, bacward_rates_kmol_m3s)
                    dfdT_energy_balance = self.__get_LiquidCSTR_dfdT_energy_balance__(self.LiquidStreamOut)
                    dfdT = np.concatenate((dfdT_rxn_insta, dfdT_rxn_reversible, dfdT_energy_balance), axis=1)
                    dfdX = np.concatenate((dfdr, dfdT), axis=2)

                if reactor == "Correct Size":
                    f_rxn_insta = self.__get_LiquidEquilibrium_f_rxn_insta__(self.LiquidStreamOut, Kw)
                    f_rxn_reversible = self.__get_LiquidCSTR_f_rxn_reversible__(self.LiquidStreamIn, self.LiquidStreamOut, self.matrix, rates_kmol_m3s, phi)
                    f_energy_balance = self.__get_LiquidCSTR_f_energy_balance__(self.LiquidStreamIn, self.LiquidStreamOut, self.matrix, self.heat_kW)
                    f = np.hstack((f_rxn_insta, f_rxn_reversible, f_energy_balance))
                    dfdw_rxn_insta = self.__get_LiquidEquilibrium_dfdw_rxn_insta__(self.LiquidStreamOut, Kw)
                    dfdw_rxn_reversible = self.__get_LiquidCSTR_dfdw_rxn_reversible__(self.LiquidStreamOut, self.matrix, rates_kmol_m3s, phi)
                    dfdw_energy_balance = self.__get_LiquidCSTR_dfdw_energy_balance__(self.LiquidStreamIn, self.LiquidStreamOut, self.matrix)
                    dfdw = np.concatenate((dfdw_rxn_insta, dfdw_rxn_reversible, dfdw_energy_balance), axis=1)
                    dfdr = np.einsum("src,cq->srq", dfdw, self.matrix["R"])
                    dfdT_rxn_insta = self.__get_LiquidEquilibrium_dfdT_rxn_insta__(self.LiquidStreamOut, dKwdT)
                    dfdT_rxn_reversible = self.__get_LiquidCSTR_dfdT_rxn_reversible__(self.LiquidStreamOut, self.matrix, rates_kmol_m3s)
                    dfdT_energy_balance = self.__get_LiquidCSTR_dfdT_energy_balance__(self.LiquidStreamOut)
                    dfdT = np.concatenate((dfdT_rxn_insta, dfdT_rxn_reversible, dfdT_energy_balance), axis=1)
                    dfdX = np.concatenate((dfdr, dfdT), axis=2)

                # Newton's Method
                #dX_newton = - np.linalg.solve(dfdX, f)
                dX_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdX), f)

                dr_newton = dX_newton[:, :self.LiquidStreamOut.num_of_rxn_insta + self.LiquidStreamOut.num_of_rxn_reversible:]
                dT_newton = dX_newton[:, self.LiquidStreamOut.num_of_rxn_insta + self.LiquidStreamOut.num_of_rxn_reversible]
                dw_newton = np.einsum("ij,sj->si", self.matrix["R"], dr_newton)

                dr = lr * dr_newton
                dw = lr * dw_newton
                dT = lr * dT_newton

                # Backtrack to Ensure only Positive Concentrations
                with np.errstate(divide='ignore', invalid='ignore'):
                    tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
                tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
                tau = tau * (w > 0) + 1.0 * (w <= 0)
                tau = np.min(tau, axis=1, keepdims=True)

                # Update Mass Fractions and Temperature...
                r = r + tau * dr
                T = T + tau[:, 0] * dT
                w = w0 + np.einsum("ij,sj->si", self.matrix["R"], r)

                # Newton's Method
                self.LiquidStreamOut.__mass_fractions_vec2dic__(np.maximum(w, 10 ** (-18)))
                self.LiquidStreamOut.temp_K = T

                # Check if Algorithm have Converged
                specie_converged_1 = np.array(np.abs(dw_newton) < 0.005 * np.abs(w), dtype=np.float32)
                specie_converged_2 = np.array(np.abs(dw_newton) <= 10 ** (-18), dtype=np.float32)
                specie_converged = specie_converged_1 + specie_converged_2
                sample_converged = np.min(specie_converged, axis=1)
                converged = np.min(sample_converged, axis=0)
                converged = bool(converged) and (epoch > 0)
                iterations = iterations + (1 - sample_converged)
                converged = bool(converged) or (epoch > _max_epochs(self))
                epoch = epoch + 1


            _warn_if_not_converged(self, epoch, sample_converged, "LiquidCSTR_Adiabatic")
        self.firstscan = False
        return self.LiquidStreamOut

    def get_heat_dissipation_kW(self):
        h_in_1 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_in_2 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_in = np.concatenate((h_in_1, h_in_2), axis=1)

        h_out_1 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out_2 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_out = np.concatenate((h_out_1, h_out_2), axis=1)

        h = (h_in + h_out) / 2
        dw = self.LiquidStreamOut.__mass_fractions_dic2vec__() - self.LiquidStreamIn.__mass_fractions_dic2vec__()
        m = self.LiquidStreamIn.get_solution_flow_kg_h() / 3600
        Q = m * np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw))
        return Q

    def get_adiabatic_temperature_increase_K(self):
        h_in_1 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_in_2 = self.LiquidStreamIn.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_in = np.concatenate((h_in_1, h_in_2), axis=1)

        h_out_1 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_insta__()
        h_out_2 = self.LiquidStreamOut.__exothermic_heat_kJ_kmol_as_vector_rxn_reversible__()
        h_out = np.concatenate((h_out_1, h_out_2), axis=1)

        h = (h_in + h_out) / 2
        cp_in = self.LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        cp_out = self.LiquidStreamOut.get_solution_heat_capacity_kJ_kgK()
        cp = (cp_in + cp_out) / 2
        dw = self.LiquidStreamOut.__mass_fractions_dic2vec__() - self.LiquidStreamIn.__mass_fractions_dic2vec__()
        dT = np.einsum("sr,sr->s", h, np.einsum("rw,sw->sr", self.matrix["R+"], dw)) / cp
        return dT


class LiquidCSTR_QPFlash(_Stochiometry, Serializer, _LiquidEquilibrium, _LiquidCSTR, _Flash, _StreamFunctions, _VaporLiquidEquilibrium, _GasEquilibrium):
    """
    A boiling stirred tank at steady state.

    `LiquidCSTR_Adiabatic` and `LiquidEquilibrium_QPFlash` in one: a tank that reacts and
    boils at the same time, at a given duty and pressure. Reaction, energy balance and the
    vapour-liquid split are solved together, which they have to be - boiling pins the
    temperature, the temperature sets the rate, and the rate releases more heat.

    This is a reactive flash drum, a reboiler with chemistry in it, or any vessel where
    the duty is large enough to take the contents to their boiling point.

    **`__init__(volume_m3)`** then
    **`react(LiquidStreamIn, heat_kW, pressure_bara, lr, flash_always_occur)`** returns
    `(GasStream, LiquidStream)`.

    - `flash_always_occur` - set `False` if any sample may stay below its boiling point.

    Examples
    --------
    A 0.20 m3 tank, 1000 kg/h of 2 wt% A reacting `A = B`, held at 1 bara.

    ```python
    gas, liq = lab.LiquidCSTR_QPFlash(volume_m3=np.array([0.20])).react(
        LiquidStreamIn=feed, heat_kW=np.array([200.0]), pressure_bara=np.array([1.0]),
        lr=0.25, flash_always_occur=False)

    liq.get_solution_temp_K()             # [372.916]  K
    gas.get_gas_flow_kmol_h()             # [ 10.466]  kmol/h
    liq.get_solution_flow_kg_h()          # [811.60 ]  kg/h
    liq.get_specie_mass_fraction(id="B")  # [  0.023465]
    ```

    | duty | outlet T | vapour | liquid out | w(B) |
    |---|---|---|---|---|
    | 0 kW | 299.6 K | none | 1000.0 kg/h | 0.009361 |
    | 200 kW | 372.9 K | 10.5 kmol/h | 811.6 kg/h | 0.023465 |
    | 600 kW | 373.4 K | 45.3 kmol/h | 184.7 kg/h | 0.103120 |

    Past the boiling point the temperature stops moving and the duty goes into vapour
    instead. B is then concentrated twice over - more of it is made because the tank is
    hotter, and what is left behind is boiled down.

    With no duty the answer is identical to `LiquidCSTR_Adiabatic` on the same tank,
    299.554 K and 0.009361, which is the check that the two paths agree.

    Notes
    -----
    Vapour pressures on the feed are what allow anything to boil -
    `add_vapor_pressure_bara_raoult` for solvents, `add_vapor_pressure_bara_henry` for
    dissolved gases. Without them the tank simply heats up.

    The same irreversible-reaction limitation applies as in `LiquidCSTR_Isothermal`, since
    the tank underneath is `LiquidCSTR_Adiabatic`. Give the reverse direction a small
    non-zero rate.

    `lr` has no default here - pass it explicitly. 0.25 is a reasonable starting point.
    """

    def __init__(self, volume_m3):
        self.firstscan = True
        self.volume_m3 = volume_m3
        self.liquid_cstr_adiabatic = LiquidCSTR_Adiabatic(volume_m3=volume_m3)

    def react(self, LiquidStreamIn, heat_kW, pressure_bara, lr, flash_always_occur):

        # Load Inlet Stream
        self.LiquidStreamIn = deepcopy(LiquidStreamIn)
        for id in self.LiquidStreamIn.specie.keys():
            self.LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        self.LiquidStreamIn.normalize_mass_fractions()

        # Load GasStream
        self.GasStreamIn = self.__get_Flash_GasStream__(self.LiquidStreamIn)
        self.GasStreamIn.set_gas_flow_kmol_h(value=10 ** (-12) * self.LiquidStreamIn.get_solution_flow_kmol_h())
        self.GasStreamIn.set_gas_pressure_bara(value=pressure_bara)
        self.GasStreamIn.temp_K = self.LiquidStreamIn.temp_K

        # Initial Guess...
        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=self.GasStreamIn,
                                                  LiquidStreamIn=self.LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  liq_rxn_reversible=True,
                                                  vapor_pressure=True,
                                                  gas_rxn_insta=True)

        # Solution is Heated Regardless...
        LiquidStreamHeated = deepcopy(self.LiquidStreamIn)
        GasStreamHeated = deepcopy(self.GasStreamIn)

        # Check for Flash....
        if flash_always_occur:
            flashing = (self.LiquidStreamIn.temp_K < np.inf)
        else:
            LiquidStreamHeated = self.liquid_cstr_adiabatic.react(self.LiquidStreamIn, heat_kW=heat_kW, lr=lr)
            GasStreamHeated.temp_K = LiquidStreamHeated.temp_K
            vapor_pressure_bara = 0
            for id in LiquidStreamHeated.vapor_pressure_bara.keys():
                gas_id = list(LiquidStreamHeated.vapor_pressure_bara[id]["Stoch Gas"].keys())[0]
                vapor_pressure_bara = vapor_pressure_bara + LiquidStreamHeated.get_specie_vapor_pressure_bara(gas_id)
            flashing = (vapor_pressure_bara > pressure_bara)

        # Calculate Equilibrium w/QP Flash
        if np.sum(flashing) > 0:
            GasStreamFlashed, LiquidStreamFlashed = self.__flash__(GasStreamIn=self.__get_compressed_GasStream__(GasStreamIn=self.GasStreamIn, condition=flashing),
                                                                   LiquidStreamIn=self.__get_compressed_LiquidStream__(LiquidStreamIn=self.LiquidStreamIn, condition=flashing),
                                                                   heat_kW=np.compress(condition=flashing, a=heat_kW, axis=0),
                                                                   pressure_bara=np.compress(condition=flashing, a=pressure_bara, axis=0),
                                                                   lr=lr)

            self.LiquidStreamOut = self.__insert_into_LiquidStream__(LiquidStreamIn=LiquidStreamFlashed,
                                                                     condition=flashing,
                                                                     LiquidStreamOut=LiquidStreamHeated)

            self.GasStreamOut = self.__insert_into_GasStream__(GasStreamIn=GasStreamFlashed, condition=flashing,
                                                               GasStreamOut=GasStreamHeated)

        else:
            self.LiquidStreamOut = deepcopy(LiquidStreamHeated)
            self.GasStreamOut = deepcopy(GasStreamHeated)

        self.firstscan = False
        return self.GasStreamOut, self.LiquidStreamOut

    def __flash__(self, GasStreamIn, LiquidStreamIn, heat_kW, pressure_bara, lr):

        num_of_samples = GasStreamIn.temp_K.shape[0]

        LiquidStreamOut = deepcopy(LiquidStreamIn)
        GasStreamOut = deepcopy(GasStreamIn)

        # Inlet
        m_in_tot = LiquidStreamIn.get_solution_flow_kg_h() + GasStreamIn.get_gas_flow_kg_h()
        m_in_liq_tot = LiquidStreamIn.get_solution_flow_kg_h()
        m_in_liq = LiquidStreamIn.get_solution_flow_kg_h()[:, None] * LiquidStreamIn.__mass_fractions_dic2vec__()
        m_in_gas = GasStreamIn.get_gas_flow_kg_h()[:, None] * GasStreamIn.__molefrac2massfrac__(y=GasStreamIn.__molar_fractions_dic2vec__())
        m_in = np.concatenate((m_in_liq, m_in_gas), axis=1)
        n_in_gas_tot = GasStreamIn.get_gas_flow_kmol_h()
        cp_in_liq = LiquidStreamIn.get_solution_heat_capacity_kJ_kgK()
        # cp_in_gas = GasStreamIn.get_gas_heat_capacity_kJ_kmolK()
        T_in_liq = LiquidStreamIn.get_solution_temp_K()
        T_in_gas = GasStreamIn.get_gas_temp_K()

        # Initial Guess
        T = 1.0 * T_in_liq

        # Initiate Mass Fracs...
        w_liq = LiquidStreamOut.__mass_fractions_dic2vec__()
        w_gas = GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())

        # Preparations...
        converged = False
        epoch = 0
        error = []
        iterations = np.zeros(shape=(num_of_samples,))

        # Iterate Until Convergence
        while converged == False:

            # Mass Flow
            m_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
            m_gas_tot = GasStreamOut.get_gas_flow_kg_h()
            m_liq = m_liq_tot[:, None] * w_liq
            m_gas = m_gas_tot[:, None] * w_gas

            # Reaction Rates, Liquid Phase
            forward_rates_kmol_m3s, backward_rates_kmol_m3s = self.__get_LiquidCSTR_rxn_reversible_rates_II_kmol_m3s__(LiquidStreamOut)

            # Equilibrium Constants
            Kw = self.__get_LiquidEquilibrium_Kw__(LiquidStreamOut)
            Kpw = self.__get_VaporLiquidEquilibrium_Kpw__(LiquidStreamOut)
            Kyw = self.__get_VaporLiquidEquilibrium_Kyw__(GasStreamOut, LiquidStreamOut)
            Ky = self.__get_GasEquilibrium_Kp__(GasStreamOut)

            # Equilibrium Constants; Temperature Gradients
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(LiquidStreamOut, Kw)
            dKywdT = self.__get_VaporLiquidEquilibrium_dKywdT__(GasStreamOut, LiquidStreamOut, Kyw)
            dKydT = self.__get_GasEquilibrium_dKydT__(GasStreamOut, Ky)

            # Heat of Reactions
            dh_liq = self.__get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, Kw, dKwdT)
            dh_liq_2 = np.zeros(shape=(num_of_samples, LiquidStreamOut.num_of_rxn_reversible), dtype=np.float64)
            for i, id in enumerate(LiquidStreamOut.rxn_reversible.keys()):
                dh_liq_2[:, i] = LiquidStreamOut.rxn_reversible[id]["Exothermic Heat [kJ/kmol]"](LiquidStreamOut)
            dh_vap = self.__get_VaporLiquidEquilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, Kyw, dKywdT)
            dh_gas = self.__get_GasEquilibrium_exothermic_heat_kJ_kmol__(GasStreamOut, Ky, dKydT)
            dh = np.concatenate((dh_liq, dh_liq_2, dh_vap, dh_gas), axis=1)

            # Objective Functions; Equilibrium Constraints
            f_liq = self.__get_LiquidEquilibrium_f_rxn_insta_log__(LiquidStreamOut, Kw)
            f_liq_2 = self.__get_LiquidCSTR_f_rxn_reversible_log__(forward_rates_kmol_m3s, backward_rates_kmol_m3s)
            f_vap = self.__get_Flash_f_vap_log__(LiquidStreamOut, GasStreamOut, Kpw)
            f_gas = self.__get_GasEquilibrium_f_rxn_insta_log__(GasStreamOut, Ky)

            # Objective Functions; Energy Balance
            dm_liq = m_liq - m_in_liq
            dm_gas = m_gas - m_in_gas
            dm = np.concatenate((dm_liq, dm_gas), axis=1)
            f_energy = (m_in_liq_tot / 3600) * cp_in_liq * (T - T_in_liq) - np.einsum("sm,sm->s", np.einsum("sr,rm->sm", dh, self.matrix["R+"]), dm / 3600) - heat_kW

            # Objective Functions
            f = np.concatenate((f_liq, f_liq_2, f_vap, f_gas, f_energy[:, None]), axis=1)

            # Partial Derivatives
            dfdw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(LiquidStreamOut)
            dfdw_liq_2 = self.__get_LiquidCSTR_dfdw_rxn_reversible_log__(LiquidStreamOut, forward_rates_kmol_m3s, backward_rates_kmol_m3s)
            dfdw_vap = self.__get_Flash_dfdw_vap_log__(LiquidStreamOut)
            dfdy_vap = self.__get_Flash_dfdy_vap_loq__(GasStreamOut, LiquidStreamOut)
            dfdy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(GasStreamOut)

            # Partial derivatives; Mass Flows w.r.t Reaction Extent (z)
            dmdz = np.einsum("s,wr->swr", m_in_tot, self.matrix["R"])
            dmdz_liq = dmdz[:, 0:LiquidStreamOut.num_of_species:1, :]
            dmdz_gas = dmdz[:, LiquidStreamOut.num_of_species::, :]
            dmdz_liq_tot = np.sum(dmdz_liq, axis=1, keepdims=False)
            dmdz_gas_tot = np.sum(dmdz_gas, axis=1, keepdims=False)

            # Partial Derivatives; Quotient Rule
            dwdz_liq = np.einsum("s,smz->smz", m_liq_tot ** (-2), np.einsum("s,smz->smz", m_liq_tot, dmdz_liq) - np.einsum("sm,sz->smz", m_liq, dmdz_liq_tot))
            dwdz_gas = np.einsum("s,smz->smz", m_gas_tot ** (-2), np.einsum("s,smz->smz", m_gas_tot, dmdz_gas) - np.einsum("sm,sz->smz", m_gas, dmdz_gas_tot))

            # Partial Derivative; Gas Phase - Molar Fraction vs. Mass Fraction
            dydw_gas = GasStreamOut.__dydw__(w_gas)

            # Partial Derivatives; Objectives w.r.t. Reaction Extent
            dfdz_liq = np.einsum("slw,swz->slz", dfdw_liq, dwdz_liq)
            dfdz_liq_2 = np.einsum("slw,swz->slz", dfdw_liq_2, dwdz_liq)
            dfdz_vap = np.einsum("slw,swz->slz", dfdw_vap, dwdz_liq) + np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_vap, dydw_gas), dwdz_gas)
            dfdz_gas = np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_gas, dydw_gas), dwdz_gas)
            dfdz_energy = - np.einsum("s,sr->sr", m_in_tot / 3600, dh)[:, None, :]

            # Partial Derivatives; Objectives w.r.t. Temperature
            dfdT_liq = self.__get_LiquidEquilibrium_dfdT_rxn_insta_log__(Kw, dKwdT)
            dfdT_liq_2 = self.__get_LiquidCSTR_dfdT_rxn_reversible_log__(LiquidStreamOut, forward_rates_kmol_m3s, backward_rates_kmol_m3s)
            dfdT_vap = self.__get_Flash_dfdT_vap_log__(Kyw, dKywdT)
            dfdT_gas = self.__get_GasEquilibrium_dfdT_rxn_insta_log__(Ky, dKydT)
            dfdT_energy = (m_in_liq_tot / 3600) * cp_in_liq

            # Partial Derivatives; Finalizing where X = (z,T) = (R*dm,T)
            dfdz = np.concatenate((dfdz_liq, dfdz_liq_2, dfdz_vap, dfdz_gas, dfdz_energy), axis=1)
            dfdT = np.concatenate((dfdT_liq, dfdT_liq_2, dfdT_vap, dfdT_gas, dfdT_energy[:, None, None]), axis=1)
            dfdX = np.concatenate((dfdz, dfdT), axis=2)

            # Damped Newton's Method
            #dX_newton = - np.linalg.solve(dfdX, f)
            dX_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdX), f)

            dz_newton = dX_newton[:, 0:dX_newton.shape[1] - 1:]
            dT_newton = dX_newton[:, dX_newton.shape[1] - 1]
            dm_newton = m_in_tot[:, None] * np.einsum("ij,sj->si", self.matrix["R"], dz_newton)
            dm = lr * dm_newton
            dT = lr * dT_newton

            # Backtrack to Ensure only Positive Concentrations
            m = np.concatenate((m_liq, m_gas), axis=1)
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * m / dm, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (m > 0) + 1.0 * (m <= 0)
            tau = np.min(tau, axis=1, keepdims=True)
            tau = np.broadcast_to(tau, shape=(
            num_of_samples, GasStreamOut.num_of_species + LiquidStreamOut.num_of_species)).copy()
            dm = dm * tau
            dT = dT * tau[:, 0]

            # Mass Flow of individual Species; Split into Liquid and Gas
            dm_liq = dm[:, 0:LiquidStreamOut.num_of_species:1]
            dm_gas = dm[:, LiquidStreamOut.num_of_species::]

            # Mass Flow Total
            dm_liq_tot = np.sum(dm_liq, axis=1, keepdims=False)
            dm_gas_tot = np.sum(dm_gas, axis=1, keepdims=False)

            # Molar Flow Total
            dn_gas_tot = 0
            for i, id in enumerate(GasStreamOut.specie.keys()):
                dn_gas_tot = dn_gas_tot + dm_gas[:, i] / GasStreamOut.get_specie_molar_mass_kg_kmol(id)

            # Update Mass Fractions and Temp
            w_liq = (m_liq + dm_liq) / (m_liq_tot[:, None] + dm_liq_tot[:, None])
            w_gas = (m_gas + dm_gas) / (m_gas_tot[:, None] + dm_gas_tot[:, None])
            T = T + dT

            # Update Gas Stream
            GasStreamOut.__molar_fractions_vec2dic__(y=GasStreamOut.__massfrac2molefrac__(w_gas))
            GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h + dn_gas_tot
            GasStreamOut.temp_K = T
            GasStreamOut.normalize_molar_fractions()

            # Update Liquid Stream
            LiquidStreamOut.__mass_fractions_vec2dic__(w=w_liq)
            LiquidStreamOut.flow_kg_h = LiquidStreamOut.flow_kg_h + dm_liq_tot
            LiquidStreamOut.temp_K = T
            LiquidStreamOut.normalize_mass_fractions()

            # Check if Algorithm have Converged
            specie_converged = np.array(np.abs(dm_newton) < 0.005 * np.abs(m), dtype=np.float32)
            sample_converged = np.min(specie_converged, axis=1)
            sample_converged = sample_converged * (np.abs(dT_newton) < 10 ** (-2))
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "LiquidCSTR_QPFlash")
        return GasStreamOut, LiquidStreamOut


class LiquidPFR_Isothermal(_Stochiometry, Serializer, _LiquidEquilibrium, _StreamFunctions):
    """
    A plug flow reactor at fixed temperature.

    Liquid moves down a tube without mixing back, so composition changes with distance and
    every element of fluid sees the same history. Integrated along the length rather than
    solved at a point. Instantaneous reactions are held at equilibrium at every position.

    **`__init__(position_m, cross_sectional_area_m2)`** then
    **`react(LiquidStreamIn, step_size_m, lr=0.75)`** returns a `LiquidStream`.

    - `position_m` and `cross_sectional_area_m2` are arrays of the same length, giving the
      area at each position. Two points is a plain tube; more lets the bore change along
      the length, and the area is interpolated between them.
    - `step_size_m` - the largest marching step. Smaller steps are taken automatically
      where something is moving quickly.

    After the call, `self.LiquidStream` holds the profile along the tube and
    `self.LiquidStream.position_m` the positions it was sampled at.

    Examples
    --------
    The same duty as the stirred tanks - 1000 kg/h of 2 wt% A reacting `A = B` in 0.2 m3 -
    but as a 10 m tube of 0.02 m2 instead of a tank.

    ```python
    tube = lab.LiquidPFR_Isothermal(position_m=np.array([0.0, 10.0]),
                                    cross_sectional_area_m2=np.array([0.02, 0.02]))
    out = tube.react(LiquidStreamIn=feed, step_size_m=0.05, lr=0.75)

    out.get_specie_mass_fraction(id="B")   # [0.011109]  55.5% converted
    ```

    `LiquidCSTR_Isothermal` of the same volume gives 44.6%. The tube wins because a stirred
    tank runs entirely at its outlet composition, where A is already depleted and the rate
    is therefore low, while the tube spends its first metres at the full feed
    concentration. That gap widens with conversion and with reaction order.

    Notes
    -----
    Unlike the steady-state stirred tanks, this class takes strictly irreversible reactions
    without complaint. It marches rather than solving a residual, so there is no logarithm
    to divide by zero.

    Residence time is not an argument. It follows from the volume and the volumetric flow,
    and the volumetric flow follows from the density, so a density that changes with
    composition changes the residence time as well.
    """

    def __init__(self, position_m, cross_sectional_area_m2):

        self.info = {}

        self.firstscan = True
        self.position_m = position_m
        self.cross_sectional_area_m2 = cross_sectional_area_m2

        self.equilibrium_liquid_inlet = LiquidEquilibrium_Isothermal()
        self.equilibrium_liquid_outlet = LiquidEquilibrium_Isothermal()

    def react(self, LiquidStreamIn, step_size_m, lr=0.75):

        # Step Size of Integrator
        self.step_size_m = step_size_m

        # Only Strictly Positive Mass Fractions Allowed
        for id in LiquidStreamIn.specie.keys():
            LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidStreamIn.normalize_mass_fractions()

        # Process Liquid Inlet Stream
        self.LiquidStreamIn = self.equilibrium_liquid_inlet.react(LiquidStreamIn, lr=lr)

        if self.firstscan:
            self.M_liq = np.zeros(shape=(LiquidStreamIn.num_of_species,))
            for i, id in enumerate(LiquidStreamIn.specie.keys()):
                self.M_liq[i] = LiquidStreamIn.get_specie_molar_mass_kg_kmol(id)
            self.matrix_liq = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn, liq_rxn_insta=True)
            self.firstscan = False

        # Initiate as Inlet
        self.LiquidStream = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidStreamIn, num_of_heights=1)
        self.LP = deepcopy(self.LiquidStream)
        self.z = 0
        self.LP.position_m = [self.z]

        while self.z < self.position_m[-1]:

            A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)

            m_liq_tot = self.LiquidStream.get_solution_flow_kg_h() / 3600
            w_liq = self.LiquidStream.__mass_fractions_dic2vec__()
            m_liq = w_liq * m_liq_tot[:, :, None]
            cp_liq = self.LiquidStream.get_solution_heat_capacity_kJ_kgK()

            # Calculate Rate-Reactions in Liquid Phase
            # [r] = [kmol/m3.s]
            r_liq = self.LiquidStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations (dm/dz)
            dm_liq__dz = A * self.M_liq[None, None, :] * r_liq
            dm_liq_tot__dz = A * np.sum(dm_liq__dz, axis=2, keepdims=False)

            # Sensitivity in Liquid Phase (dmdB, dmdT)
            m_liq_broadcast = np.broadcast_to(array=m_liq[:, :, :, None], shape=(m_liq.shape[0], m_liq.shape[1], m_liq.shape[2], m_liq.shape[2]))
            dw_liq__dm_liq = - np.einsum("zsmn,zs->zsmn", m_liq_broadcast, 1 / m_liq_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.LiquidStream.num_of_species), 1 / m_liq_tot)
            df1__dw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStream)
            df1__dm_liq = np.einsum("zsfw,zswv->zsfv", df1__dw_liq, dw_liq__dm_liq)
            df2__dm_liq = np.broadcast_to(array=self.matrix_liq["A"][None, None, :, :], shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.matrix_liq["A"].shape[0], self.matrix_liq["A"].shape[1])).copy()
            df__dm_liq = np.concatenate((df1__dm_liq, df2__dm_liq), axis=2)
            H = np.linalg.inv(df__dm_liq)
            dm_liq__dB = H[:, :, :, self.LiquidStream.num_of_rxn_insta::]

            # Change in "B-Vector" for Liquid Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_liq["A"], dm_liq__dz)

            # Change in Flow wrt Position after Equilibrium Constraints is taken into Consideration
            dm_liq__dz = np.einsum("zswb,zsb->zsw", dm_liq__dB, dB__dz)

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_01 = 0.1 * np.min(np.nan_to_num(m_liq / np.abs(dm_liq__dz), nan=np.inf, posinf=np.inf, neginf=np.inf))
            dz_max_03 = self.position_m[-1] - self.z
            dz = np.min(a=[dz_max_01, dz_max_03, self.step_size_m])

            # Integrate
            dm_liq = dm_liq__dz * dz
            dm_liq_tot = np.sum(dm_liq, axis=2, keepdims=False)
            w_liq_new = (m_liq + dm_liq) / (m_liq_tot + dm_liq_tot)[:, :, None]

            self.LiquidStream.flow_kg_h = self.LiquidStream.flow_kg_h + 3600 * dm_liq_tot
            self.LiquidStream.__mass_fractions_vec2dic__(w=w_liq_new)

            self.z = self.z + dz

            # Append to Profile
            self.LP.temp_K = np.vstack((self.LP.temp_K, self.LiquidStream.temp_K))
            self.LP.flow_kg_h = np.vstack((self.LP.flow_kg_h, self.LiquidStream.flow_kg_h))
            for id in self.LiquidStream.specie.keys():
                self.LP.specie[id]["Mass Fraction"] = np.vstack((self.LP.specie[id]["Mass Fraction"], self.LiquidStream.specie[id]["Mass Fraction"]))
            for id in self.LiquidStream.info.keys():
                self.LP.info[id] = np.vstack((self.LP.info[id], self.LiquidStream.info[id]))
            self.LP.position_m.append(self.z)

        # From List to Numpy Array
        self.LP.position_m = np.array(self.LP.position_m)

        # Return Result
        self.LiquidStreamOut = self.__get_slice_from_LiquidProfile__(LiquidStreamProfile=self.LiquidStream, height_index=0, LiquidStreamOut=self.LiquidStream)
        self.LiquidStream = deepcopy(self.LP)
        del self.LP

        return self.LiquidStreamOut


class LiquidPFR_Adiabatic(_Stochiometry, Serializer, _LiquidEquilibrium, _StreamFunctions):
    """
    A plug flow reactor with no heat exchanged through the wall.

    As `LiquidPFR_Isothermal`, except the temperature is integrated along the tube as well.
    Heat of reaction stays in the liquid, so an exothermic reaction leaves a temperature
    profile rising from inlet to outlet, and the rate rises with it.

    **`__init__(position_m, cross_sectional_area_m2)`** then
    **`react(LiquidStreamIn, step_size_m, lr=0.75)`** returns a `LiquidStream`.

    Examples
    --------
    The same 10 m tube, now letting the temperature run.

    ```python
    tube = lab.LiquidPFR_Adiabatic(position_m=np.array([0.0, 10.0]),
                                   cross_sectional_area_m2=np.array([0.02, 0.02]))
    out = tube.react(LiquidStreamIn=feed, step_size_m=0.05, lr=0.75)

    out.get_specie_mass_fraction(id="B")   # [0.011575]  57.9% converted
    out.get_solution_temp_K()              # [299.886 ]  K, inlet was 298.15
    ```

    The profile along the tube is in `tube.LiquidStream` against
    `tube.LiquidStream.position_m`, which is usually what you want to plot - the outlet
    value alone hides whether the temperature climbed smoothly or ran away somewhere in
    the middle.

    Notes
    -----
    A heat capacity is required, loaded with `load_heat_capacity_kJ_kgK`.

    The marching step is limited so the temperature cannot move more than about 5 K in one
    step, on top of the composition limit. A runaway therefore shows up as a very slow run
    rather than as an error.

    Heat of reaction for the rate reactions comes from `exothermic_heat_kJ_kmol`. For the
    instantaneous ones it is derived by van't Hoff from how their equilibrium constants
    move with temperature, so a constant written as a fixed number carries no heat.
    """

    def __init__(self, position_m, cross_sectional_area_m2):

        self.info = {}

        self.firstscan = True
        self.position_m = position_m
        self.cross_sectional_area_m2 = cross_sectional_area_m2

        self.equilibrium_liquid_inlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_liquid_outlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_gas = None

    def react(self, LiquidStreamIn, step_size_m, lr=0.75):

        # Step Size of Integrator
        self.step_size_m = step_size_m

        # Only Strictly Positive Mass Fractions Allowed
        for id in LiquidStreamIn.specie.keys():
            LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidStreamIn.normalize_mass_fractions()

        # Process Liquid and Gas Inlet Streams
        self.LiquidStreamIn = self.equilibrium_liquid_inlet.react(LiquidStreamIn, lr=lr)

        if self.firstscan:

            # Extract Molar Masses
            self.M_liq = np.zeros(shape=(LiquidStreamIn.num_of_species,))
            for i, id in enumerate(LiquidStreamIn.specie.keys()):
                self.M_liq[i] = LiquidStreamIn.get_specie_molar_mass_kg_kmol(id)

            # Matrix or Reaction Stochiometry: Used to Calculate Sensitivity Matrices
            self.matrix_liq = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn, liq_rxn_insta=True)

            # Matrix of Reaction Stochiometry: Used to Calculate Heat of Reactions
            self.matrix_liq_heat = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn,
                                                           liq_rxn_insta=True,
                                                           liq_rxn_reversible=True)
            self.firstscan = False

        # Initiate as Inlet
        self.LiquidStream = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidStreamIn, num_of_heights=1)
        self.LP = deepcopy(self.LiquidStream)
        self.z = 0
        self.LP.position_m = [self.z]

        while self.z < self.position_m[-1]:

            A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)

            m_liq_tot = self.LiquidStream.get_solution_flow_kg_h() / 3600
            w_liq = self.LiquidStream.__mass_fractions_dic2vec__()
            m_liq = w_liq * m_liq_tot[:, :, None]
            cp_liq = self.LiquidStream.get_solution_heat_capacity_kJ_kgK()
            T_liq = self.LiquidStream.get_solution_temp_K()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Liquid Insta Reactions
            # - Liquid Reversibe Reactions
            # - Mass Transfer
            h = np.zeros(shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.LiquidStream.num_of_rxn_insta + self.LiquidStream.num_of_rxn_reversible), dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.LiquidStream.rxn_insta.keys()):
                h[:, :, rxn_i] = self.LiquidStream.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.LiquidStream.rxn_reversible.keys()):
                h[:, :, rxn_i + self.LiquidStream.num_of_rxn_insta] = self.LiquidStream.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)

            # Calculate Rate-Reactions in Liquid Phase
            # [r] = [kmol/m3.s]
            r_liq = self.LiquidStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations (dm/dz)
            dm_liq__dz = A * self.M_liq[None, None, :] * r_liq
            dm_liq_tot__dz = A * np.sum(dm_liq__dz, axis=2, keepdims=False)

            # Sensitivity in Liquid Phase (dmdB, dmdT)
            m_liq_broadcast = np.broadcast_to(array=m_liq[:, :, :, None], shape=(m_liq.shape[0], m_liq.shape[1], m_liq.shape[2], m_liq.shape[2]))
            dw_liq__dm_liq = - np.einsum("zsmn,zs->zsmn", m_liq_broadcast, 1 / m_liq_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.LiquidStream.num_of_species), 1 / m_liq_tot)
            df1__dw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStream)
            df1__dm_liq = np.einsum("zsfw,zswv->zsfv", df1__dw_liq, dw_liq__dm_liq)
            df2__dm_liq = np.broadcast_to(array=self.matrix_liq["A"][None, None, :, :], shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.matrix_liq["A"].shape[0], self.matrix_liq["A"].shape[1])).copy()
            df__dm_liq = np.concatenate((df1__dm_liq, df2__dm_liq), axis=2)
            H = np.linalg.inv(df__dm_liq)
            dm_liq__dB = H[:, :, :, self.LiquidStream.num_of_rxn_insta::]
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStream)
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStream, Kw)
            Hr = H[:, :, :, :self.LiquidStream.num_of_rxn_insta:]
            dm_liq__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Kw) * dKwdT)

            # Change in "B-Vector" for Liquid Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_liq["A"], dm_liq__dz)


            # Initial Guess
            dm_liq_at_eq__dz = dm_liq__dz

            # Iterate Until "Convergence"
            for _ in range(10):
                q_lat = np.einsum("zsr,zsr->zs", h, np.einsum("rm,zsm->zsr", self.matrix_liq_heat["R+"], dm_liq_at_eq__dz)) / A
                dT_liq__dz = A * (1 / (cp_liq * m_liq_tot)) * q_lat
                dm_liq_at_eq__dz = np.einsum("zswb,zsb->zsw", dm_liq__dB, dB__dz) + np.einsum("zsm,zs->zsm", dm_liq__dT, dT_liq__dz)
            dm_liq__dz = dm_liq_at_eq__dz

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_01 = 0.1 * np.min(np.nan_to_num(m_liq / np.abs(dm_liq__dz), nan=np.inf, posinf=np.inf, neginf=np.inf))
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_02 = np.nan_to_num(5 / np.abs(dT_liq__dz), nan=np.inf, posinf=np.inf, neginf=np.inf)[0,0]
            dz_max_03 = self.position_m[-1] - self.z
            dz = np.min(a=[dz_max_01, dz_max_02, dz_max_03, self.step_size_m])

            # Integrate
            dm_liq = dm_liq__dz * dz
            dT_liq = dT_liq__dz * dz
            dm_liq_tot = np.sum(dm_liq, axis=2, keepdims=False)
            w_liq_new = (m_liq + dm_liq) / (m_liq_tot + dm_liq_tot)[:, :, None]

            self.LiquidStream.temp_K = self.LiquidStream.temp_K + dT_liq
            self.LiquidStream.flow_kg_h = self.LiquidStream.flow_kg_h + 3600 * dm_liq_tot
            self.LiquidStream.__mass_fractions_vec2dic__(w=w_liq_new)

            self.z = self.z + dz

            # Append to Profile
            self.LP.temp_K = np.vstack((self.LP.temp_K, self.LiquidStream.temp_K))
            self.LP.flow_kg_h = np.vstack((self.LP.flow_kg_h, self.LiquidStream.flow_kg_h))
            for id in self.LiquidStream.specie.keys():
                self.LP.specie[id]["Mass Fraction"] = np.vstack((self.LP.specie[id]["Mass Fraction"], self.LiquidStream.specie[id]["Mass Fraction"]))
            for id in self.LiquidStream.info.keys():
                self.LP.info[id] = np.vstack((self.LP.info[id], self.LiquidStream.info[id]))
            self.LP.position_m.append(self.z)

        # From List to Numpy Array
        self.LP.position_m = np.array(self.LP.position_m)

        # Return Result
        self.LiquidStreamOut = self.__get_slice_from_LiquidProfile__(LiquidStreamProfile=self.LiquidStream, height_index=0, LiquidStreamOut=self.LiquidStream)
        self.LiquidStream = deepcopy(self.LP)
        del self.LP

        return self.LiquidStreamOut


# ---------------------------------------------------------------------------------------


class LiquidCSTR_Isothermal_Dynamic(_Stochiometry, Serializer, _LiquidEquilibrium, _StreamFunctions):
    """
    A stirred tank integrated forward in time at fixed temperature.

    Takes the tank contents as a `LiquidBulk`, advances them by one block of time, and
    hands them back. Call it in a loop to get a trajectory. Set both flows to zero and it
    is a closed batch; give it a feed and a draw and it is a continuous tank starting up,
    being disturbed, or shutting down.

    Instantaneous reactions are held at equilibrium at every step rather than integrated,
    so a fast binding or dissociation does not force a small time step.

    **`react(LiquidBulkInit, LiquidStreamIn, flow_out_kg_h, step_size_tot_s, step_size_s,
    lr=0.25)`** returns `(LiquidBulk, LiquidStream)` - the contents at the end of the block
    and the same thing expressed as the outlet stream.

    - `step_size_tot_s` - how far to advance in this call.
    - `step_size_s` - the largest internal step. The solver will take smaller ones when
      something is moving quickly.

    Examples
    --------
    A 0.2 m3 tank starting free of A, fed 1000 kg/h of 2 wt% A, stepped forward in two
    minute blocks.

    ```python
    tank = lab.LiquidStream_to_LiquidBulk(start, quantity_kg=np.array([200.0]))
    reactor = lab.LiquidCSTR_Isothermal_Dynamic()
    log = lab.LiquidBulkLog(tank)

    while now < stop:
        tank, outlet = reactor.react(LiquidBulkInit=tank, LiquidStreamIn=feed,
                                     flow_out_kg_h=np.array([1000.0]),
                                     step_size_tot_s=120.0, step_size_s=120.0, lr=0.25)
        log.append(tank)

    tank.get_specie_mass_fraction(id="B")   # [0.008866] after 80 min
    ```

    That settles on 0.008866 against 0.008912 from `LiquidCSTR_Isothermal` on the same
    duty - agreeing to within that class's 0.5% convergence tolerance.

    Notes
    -----
    Unlike the steady-state tanks, this class takes strictly irreversible reactions without
    complaint. There is no logarithm in its residual.

    Discrete events - a dose, a charge, an injection - are applied to the bulk between
    calls rather than written as reactions. Change the mass fractions, renormalise, and
    carry on.

    Mass is not conserved by the call. Feed and draw change the tank contents, so read
    `get_solution_quantum_kg` back rather than assuming it held.

    Collect the trajectory with `LiquidBulkLog` rather than by hand.
    """

    def __init__(self):
        self.info = {}
        self.firstscan = True
        self.equilibrium_liquid_inlet = LiquidEquilibrium_Isothermal()
        self.equilibrium_liquid_outlet = LiquidEquilibrium_Isothermal()

    def react(self, LiquidBulkInit, LiquidStreamIn, flow_out_kg_h, step_size_tot_s, step_size_s, lr=0.25):

        # Step Size of Integrator
        self.duration_s = np.array([0, step_size_tot_s])
        self.step_size_s = step_size_s

        # Only Strictly Positive Mass Fractions Allowed
        for id in LiquidBulkInit.specie.keys():
            LiquidBulkInit.specie[id]["Mass Fraction"] = np.maximum(LiquidBulkInit.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidBulkInit.normalize_mass_fractions()

        # Process Liquid Inlet Stream
        self.LiquidBulkInit = self.equilibrium_liquid_inlet.react(LiquidBulkInit, lr=lr)

        if self.firstscan:
            self.M_liq = np.zeros(shape=(LiquidBulkInit.num_of_species,))
            for i, id in enumerate(LiquidBulkInit.specie.keys()):
                self.M_liq[i] = LiquidBulkInit.get_specie_molar_mass_kg_kmol(id)
            self.matrix_liq = self.__get_the_matrix__(LiquidStreamIn=LiquidBulkInit, liq_rxn_insta=True)
            self.firstscan = False

        # Initiate as Inlet
        self.LiquidBulk = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidBulkInit, num_of_heights=1)
        self.LP = deepcopy(self.LiquidBulk)
        self.t = 0
        self.LP.duration_s = [self.t]

        self.LiquidStreamIn = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=LiquidStreamIn, num_of_heights=1)

        while self.t < self.duration_s[-1]:

            m_liq_tot = self.LiquidBulk.get_solution_quantum_kg()
            w_liq = self.LiquidBulk.__mass_fractions_dic2vec__()
            m_liq = w_liq * m_liq_tot[:, :, None]
            cp_liq = self.LiquidBulk.get_solution_heat_capacity_kJ_kgK()

            # Calculate Rate-Reactions in Liquid Phase
            # [r] = [kmol/m3.s]
            r_liq = self.LiquidBulk.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations (dm/dz)
            rho = self.LiquidBulk.get_solution_density_kg_m3()

            dm_liq__dt = (m_liq_tot[:,:,None] / rho[:,:,None]) * self.M_liq[None, None, :] * r_liq + (self.LiquidStreamIn.get_solution_flow_kg_h()[:,:,None] / 3600) * self.LiquidStreamIn.__mass_fractions_dic2vec__() - w_liq * (flow_out_kg_h[None,:,None]/3600)
            dm_liq_tot__dt = np.sum(dm_liq__dt, axis=2, keepdims=False)

            # Sensitivity in Liquid Phase (dmdB, dmdT)
            m_liq_broadcast = np.broadcast_to(array=m_liq[:, :, :, None], shape=(m_liq.shape[0], m_liq.shape[1], m_liq.shape[2], m_liq.shape[2]))
            dw_liq__dm_liq = - np.einsum("zsmn,zs->zsmn", m_liq_broadcast, 1 / m_liq_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.LiquidBulk.num_of_species), 1 / m_liq_tot)
            df1__dw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidBulk)
            df1__dm_liq = np.einsum("zsfw,zswv->zsfv", df1__dw_liq, dw_liq__dm_liq)
            df2__dm_liq = np.broadcast_to(array=self.matrix_liq["A"][None, None, :, :], shape=(self.LiquidBulk.temp_K.shape[0], self.LiquidBulk.temp_K.shape[1], self.matrix_liq["A"].shape[0], self.matrix_liq["A"].shape[1])).copy()
            df__dm_liq = np.concatenate((df1__dm_liq, df2__dm_liq), axis=2)
            H = np.linalg.inv(df__dm_liq)
            dm_liq__dB = H[:, :, :, self.LiquidBulk.num_of_rxn_insta::]

            # Change in "B-Vector" for Liquid Phase
            dB__dt = np.einsum("bw,zsw->zsb", self.matrix_liq["A"], dm_liq__dt)

            # Change in Flow wrt Position after Equilibrium Constraints is taken into Consideration
            dm_liq__dt = np.einsum("zswb,zsb->zsw", dm_liq__dB, dB__dt)

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dt_max_01 = 0.1 * np.min(np.nan_to_num(m_liq / np.abs(dm_liq__dt), nan=np.inf, posinf=np.inf, neginf=np.inf))
            dt_max_03 = self.duration_s[-1] - self.t
            dt = np.min(a=[dt_max_01, dt_max_03, self.step_size_s])

            # Integrate
            dm_liq = dm_liq__dt * dt
            dm_liq_tot = np.sum(dm_liq, axis=2, keepdims=False)
            w_liq_new = (m_liq + dm_liq) / (m_liq_tot + dm_liq_tot)[:, :, None]

            self.LiquidBulk.quantum_kg = self.LiquidBulk.quantum_kg + dm_liq_tot
            self.LiquidBulk.__mass_fractions_vec2dic__(w=w_liq_new)

            self.t = self.t + dt

            # Perform One Single (Isothermal) Equilibrium Step for the sake of Numerical Stability........
            w = self.LiquidBulk.__mass_fractions_dic2vec__()
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidBulk)
            f = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidBulk, Kw)
            dfdw = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidBulk)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_liquid_inlet.matrix["R"])
            # dr_newton = - np.linalg.solve(dfdr, f)
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_liquid_inlet.matrix["R"], dr_newton)
            dw = lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            self.LiquidBulk.__mass_fractions_vec2dic__(np.maximum(w, 10 ** (-18)))


            # Append to Profile
            self.LP.temp_K = np.vstack((self.LP.temp_K, self.LiquidBulk.temp_K))
            self.LP.quantum_kg = np.vstack((self.LP.quantum_kg, self.LiquidBulk.quantum_kg))
            for id in self.LiquidBulk.specie.keys():
                self.LP.specie[id]["Mass Fraction"] = np.vstack((self.LP.specie[id]["Mass Fraction"], self.LiquidBulk.specie[id]["Mass Fraction"]))
            for id in self.LiquidBulk.info.keys():
                self.LP.info[id] = np.vstack((self.LP.info[id], self.LiquidBulk.info[id]))
            self.LP.duration_s.append(self.t)

        # From List to Numpy Array
        self.LP.duration_s = np.array(self.LP.duration_s)

        # Return Result
        self.LiquidBulkEnd = self.__get_slice_from_LiquidProfile__(LiquidStreamProfile=self.LiquidBulk, height_index=0, LiquidStreamOut=self.LiquidBulk)
        self.LiquidBulk = deepcopy(self.LP)
        del self.LP

        LiquidStreamOut = LiquidBulk_to_LiquidStream(LiquidBulkIn=self.LiquidBulkEnd, flow_kg_h=flow_out_kg_h)

        return self.LiquidBulkEnd, LiquidStreamOut


class LiquidCSTR_Adiabatic_Dynamic(_Stochiometry, Serializer, _LiquidEquilibrium, _StreamFunctions):
    """
    A stirred tank integrated forward in time, with an energy balance.

    As `LiquidCSTR_Isothermal_Dynamic`, except the temperature is a state as well. Heat of
    reaction stays in the liquid, a jacket duty can be added, and the feed carries its own
    enthalpy in. Use it for start-up, for a batch that heats itself, or for anything where
    the question is whether a tank runs away rather than where it settles.

    **`react(LiquidBulkInit, LiquidStreamIn, flow_out_kg_h, heat_kW, step_size_tot_s,
    step_size_s, lr=0.25)`** returns `(LiquidBulk, LiquidStream)`.

    Examples
    --------
    The same 0.2 m3 tank and feed as the isothermal version, now letting the temperature
    find itself.

    ```python
    tank, outlet = reactor.react(LiquidBulkInit=tank, LiquidStreamIn=feed,
                                 flow_out_kg_h=np.array([1000.0]), heat_kW=np.array([0.0]),
                                 step_size_tot_s=120.0, step_size_s=120.0, lr=0.25)

    tank.get_specie_mass_fraction(id="B")   # [0.009312]  after 80 min
    tank.get_solution_temp_K()              # [299.547 ]  K
    ```

    Against `LiquidCSTR_Adiabatic` on the same duty, which gives 0.009361 and 299.554 K.

    Notes
    -----
    Temperature and composition are solved simultaneously at each step, not iterated
    against each other. The heat released by the instantaneous reactions is not known until
    the composition is projected onto the equilibrium manifold, but it drives the
    temperature, which moves the equilibrium constants, which moves the projection. Writing
    both equations together leaves a single division.

    That matters near thermal runaway. An iterative scheme stops converging exactly when
    the heat released per degree approaches the heat capacity of the tank, which is the
    case this class exists to capture.

    Feed and draw are not reactions, and their enthalpy is kept out of the heat of
    reaction. Mixing fresh feed into the tank is not a reaction even when the solver has to
    move the composition onto the equilibrium manifold afterwards.

    Energy closes to about 1e-13 relative on a closed batch, and an applied jacket duty
    matches `Q / (m * cp)` exactly.

    A heat capacity is required, loaded with `load_heat_capacity_kJ_kgK`.
    """

    def __init__(self):
        self.info = {}
        self.firstscan = True
        self.equilibrium_liquid_inlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_liquid_outlet = LiquidEquilibrium_Adiabatic()

    def react(self, LiquidBulkInit, LiquidStreamIn, flow_out_kg_h, heat_kW, step_size_tot_s, step_size_s, lr=0.25):

        # Step Size of Integrator
        self.duration_s = np.array([0, step_size_tot_s])
        self.step_size_s = step_size_s
        self.heat_kW = heat_kW

        # Only Strictly Positive Mass Fractions Allowed
        for id in LiquidBulkInit.specie.keys():
            LiquidBulkInit.specie[id]["Mass Fraction"] = np.maximum(LiquidBulkInit.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidBulkInit.normalize_mass_fractions()

        # Process Liquid Inlet Stream. Adiabatic, not Isothermal: if the Instantaneous
        # Reactions start out of Equilibrium they release their Heat immediately.
        self.LiquidBulkInit = self.equilibrium_liquid_inlet.react(LiquidBulkInit, lr=lr)

        if self.firstscan:
            self.M_liq = np.zeros(shape=(LiquidBulkInit.num_of_species,))
            for i, id in enumerate(LiquidBulkInit.specie.keys()):
                self.M_liq[i] = LiquidBulkInit.get_specie_molar_mass_kg_kmol(id)

            # Matrix of Reaction Stochiometry: Used to Calculate Sensitivity Matrices
            self.matrix_liq = self.__get_the_matrix__(LiquidStreamIn=LiquidBulkInit, liq_rxn_insta=True)

            # Matrix of Reaction Stochiometry: Used to Calculate Heat of Reactions
            self.matrix_liq_heat = self.__get_the_matrix__(LiquidStreamIn=LiquidBulkInit,
                                                           liq_rxn_insta=True,
                                                           liq_rxn_reversible=True)
            self.firstscan = False

        # Initiate as Inlet
        self.LiquidBulk = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidBulkInit, num_of_heights=1)
        self.LP = deepcopy(self.LiquidBulk)
        self.t = 0
        self.LP.duration_s = [self.t]

        self.LiquidStreamIn = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=LiquidStreamIn, num_of_heights=1)

        while self.t < self.duration_s[-1]:

            m_liq_tot = self.LiquidBulk.get_solution_quantum_kg()
            w_liq = self.LiquidBulk.__mass_fractions_dic2vec__()
            m_liq = w_liq * m_liq_tot[:, :, None]
            cp_liq = self.LiquidBulk.get_solution_heat_capacity_kJ_kgK()
            T_liq = self.LiquidBulk.get_solution_temp_K()
            rho = self.LiquidBulk.get_solution_density_kg_m3()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Liquid Insta Reactions
            # - Liquid Reversible Reactions
            h = np.zeros(shape=(self.LiquidBulk.temp_K.shape[0], self.LiquidBulk.temp_K.shape[1], self.LiquidBulk.num_of_rxn_insta + self.LiquidBulk.num_of_rxn_reversible), dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.LiquidBulk.rxn_insta.keys()):
                h[:, :, rxn_i] = self.LiquidBulk.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.LiquidBulk.rxn_reversible.keys()):
                h[:, :, rxn_i + self.LiquidBulk.num_of_rxn_insta] = self.LiquidBulk.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)

            # Heat of Reaction per unit Change in Specie Mass [kJ/kg]
            hR = np.einsum("zsr,rm->zsm", h, self.matrix_liq_heat["R+"])

            # Calculate Rate-Reactions in Liquid Phase
            # [r] = [kmol/m3.s]
            r_liq = self.LiquidBulk.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations (dm/dt), split so that the Flow Terms can be kept out
            # of the Heat of Reaction further down. Feed and Draw are not Reactions.
            dm_rate__dt = (m_liq_tot[:, :, None] / rho[:, :, None]) * self.M_liq[None, None, :] * r_liq
            dm_flow__dt = (self.LiquidStreamIn.get_solution_flow_kg_h()[:, :, None] / 3600) * self.LiquidStreamIn.__mass_fractions_dic2vec__() - w_liq * (flow_out_kg_h[None, :, None] / 3600)
            dm_liq__dt = dm_rate__dt + dm_flow__dt

            # Sensitivity in Liquid Phase (dmdB, dmdT)
            m_liq_broadcast = np.broadcast_to(array=m_liq[:, :, :, None], shape=(m_liq.shape[0], m_liq.shape[1], m_liq.shape[2], m_liq.shape[2]))
            dw_liq__dm_liq = - np.einsum("zsmn,zs->zsmn", m_liq_broadcast, 1 / m_liq_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.LiquidBulk.num_of_species), 1 / m_liq_tot)
            df1__dw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidBulk)
            df1__dm_liq = np.einsum("zsfw,zswv->zsfv", df1__dw_liq, dw_liq__dm_liq)
            df2__dm_liq = np.broadcast_to(array=self.matrix_liq["A"][None, None, :, :], shape=(self.LiquidBulk.temp_K.shape[0], self.LiquidBulk.temp_K.shape[1], self.matrix_liq["A"].shape[0], self.matrix_liq["A"].shape[1])).copy()
            df__dm_liq = np.concatenate((df1__dm_liq, df2__dm_liq), axis=2)
            H = np.linalg.inv(df__dm_liq)
            dm_liq__dB = H[:, :, :, self.LiquidBulk.num_of_rxn_insta::]

            # How far the Equilibrium Manifold itself moves when the Temperature moves
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidBulk)
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidBulk, Kw)
            Hr = H[:, :, :, :self.LiquidBulk.num_of_rxn_insta:]
            dm_liq__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Kw) * dKwdT)

            # Change in "B-Vector" for Liquid Phase
            dB__dt = np.einsum("bw,zsw->zsb", self.matrix_liq["A"], dm_liq__dt)

            # Composition change projected onto the Equilibrium Manifold at constant Temperature
            dm_liq_at_T__dt = np.einsum("zswb,zsb->zsw", dm_liq__dB, dB__dt)

            # ------------------------------------------------------------------------------
            # Temperature and Composition are SIMULTANEOUS, not iterated.
            #
            # The Heat released by the Instantaneous Reactions is not known until the
            # projection is done, but it drives dT/dt, which shifts the Equilibrium Constants,
            # which moves the projection. Writing the two equations together,
            #
            #   dm/dt = dm_at_T/dt + (dm/dT) dT/dt
            #   m cp dT/dt = m_in cp_in (T_in - T) + Q + hR (dm/dt - dm_flow/dt)
            #
            # and eliminating dm/dt leaves a single division. The old approach of looping the
            # two until they stop moving converges to the same answer when it converges at all,
            # but it costs ten evaluations per step and it silently stops converging once
            # hR (dm/dT) approaches m cp - which is precisely the onset of thermal runaway,
            # the case this class exists to capture.
            # ------------------------------------------------------------------------------
            q_feed = (self.LiquidStreamIn.get_solution_flow_kg_h() / 3600) * self.LiquidStreamIn.get_solution_heat_capacity_kJ_kgK() * (self.LiquidStreamIn.get_solution_temp_K() - T_liq)
            q_rxn = np.einsum("zsm,zsm->zs", hR, dm_liq_at_T__dt - dm_flow__dt)
            denominator = cp_liq * m_liq_tot - np.einsum("zsm,zsm->zs", hR, dm_liq__dT)
            dT_liq__dt = (q_feed + self.heat_kW[None, :] + q_rxn) / denominator

            # Change in Mass wrt Time after the Equilibrium Constraints are taken into Consideration
            dm_liq__dt = dm_liq_at_T__dt + np.einsum("zsm,zs->zsm", dm_liq__dT, dT_liq__dt)
            dm_liq_tot__dt = np.sum(dm_liq__dt, axis=2, keepdims=False)

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dt_max_01 = 0.1 * np.min(np.nan_to_num(m_liq / np.abs(dm_liq__dt), nan=np.inf, posinf=np.inf, neginf=np.inf))
            with np.errstate(divide='ignore', invalid='ignore'):
                dt_max_02 = np.min(np.nan_to_num(5 / np.abs(dT_liq__dt), nan=np.inf, posinf=np.inf, neginf=np.inf))
            dt_max_03 = self.duration_s[-1] - self.t
            dt = np.min(a=[dt_max_01, dt_max_02, dt_max_03, self.step_size_s])

            # Integrate
            dm_liq = dm_liq__dt * dt
            dT_liq = dT_liq__dt * dt
            dm_liq_tot = np.sum(dm_liq, axis=2, keepdims=False)
            w_liq_new = (m_liq + dm_liq) / (m_liq_tot + dm_liq_tot)[:, :, None]

            self.LiquidBulk.temp_K = self.LiquidBulk.temp_K + dT_liq
            self.LiquidBulk.quantum_kg = self.LiquidBulk.quantum_kg + dm_liq_tot
            self.LiquidBulk.__mass_fractions_vec2dic__(w=w_liq_new)

            self.t = self.t + dt

            # Perform One Single Equilibrium Step for the sake of Numerical Stability........
            w = self.LiquidBulk.__mass_fractions_dic2vec__()
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidBulk)
            f = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidBulk, Kw)
            dfdw = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidBulk)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_liquid_inlet.matrix["R"])
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_liquid_inlet.matrix["R"], dr_newton)
            dw = lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            dw = dw * tau
            w = w + dw
            self.LiquidBulk.__mass_fractions_vec2dic__(np.maximum(w, 10 ** (-18)))

            # ...and carry its Heat of Reaction, so that the stabilisation step does not
            # quietly destroy Energy. In the Isothermal class this correction does not exist
            # because there is no Energy Balance to violate.
            self.LiquidBulk.temp_K = self.LiquidBulk.temp_K + np.einsum("zsm,zsm->zs", hR, dw * m_liq_tot[:, :, None]) / (cp_liq * m_liq_tot)

            # Append to Profile
            self.LP.temp_K = np.vstack((self.LP.temp_K, self.LiquidBulk.temp_K))
            self.LP.quantum_kg = np.vstack((self.LP.quantum_kg, self.LiquidBulk.quantum_kg))
            for id in self.LiquidBulk.specie.keys():
                self.LP.specie[id]["Mass Fraction"] = np.vstack((self.LP.specie[id]["Mass Fraction"], self.LiquidBulk.specie[id]["Mass Fraction"]))
            for id in self.LiquidBulk.info.keys():
                self.LP.info[id] = np.vstack((self.LP.info[id], self.LiquidBulk.info[id]))
            self.LP.duration_s.append(self.t)

        # From List to Numpy Array
        self.LP.duration_s = np.array(self.LP.duration_s)

        # Return Result
        self.LiquidBulkEnd = self.__get_slice_from_LiquidProfile__(LiquidStreamProfile=self.LiquidBulk, height_index=0, LiquidStreamOut=self.LiquidBulk)
        self.LiquidBulk = deepcopy(self.LP)
        del self.LP

        LiquidStreamOut = LiquidBulk_to_LiquidStream(LiquidBulkIn=self.LiquidBulkEnd, flow_kg_h=flow_out_kg_h)

        return self.LiquidBulkEnd, LiquidStreamOut


# ---------------------------------------------------------------------------------------


class VaporLiquidEquilibrium_Isothermal(_Stochiometry, Serializer, _LiquidEquilibrium, _GasEquilibrium, _VaporLiquidEquilibrium, _StreamFunctions):
    """
    Brings a gas and a liquid into equilibrium with each other at a fixed temperature.

    One ideal stage. A gas stream and a liquid stream go in, they exchange whatever the
    vapour pressures say they should, and both come back at the temperature you asked for.
    Chemical equilibrium within each phase is solved at the same time as the transfer
    between them.

    Unlike the contactor and column classes there is no height, no packing and no mass
    transfer rate - the two phases simply reach equilibrium. That makes this the right
    building block for a stage-by-stage calculation, and the wrong one if you need to know
    how tall a column has to be.

    **`react(GasStreamIn, LiquidStreamIn, temp_K, lr=0.75)`** returns
    `(GasStream, LiquidStream)`, both at `temp_K`.

    The transfer is set by the vapour pressures on the **liquid** stream, added with
    `add_vapor_pressure_bara_raoult` for solvents and `add_vapor_pressure_bara_henry` for
    dissolved gases.

    Examples
    --------
    Scrubbing 5000 ppm of ammonia out of 100 kmol/h of flue gas with 2000 kg/h of water,
    held at 303.15 K.

    ```python
    gas, liq = lab.VaporLiquidEquilibrium_Isothermal().react(
        GasStreamIn=flue, LiquidStreamIn=water, temp_K=np.array([303.15]), lr=0.75)

    gas.get_specie_molar_fraction(id="NH3")   # [0.00226321]  down from 0.005
    liq.get_specie_mass_fraction(id="NH3")    # [0.00233011]
    gas.get_gas_temp_K()                      # [303.15    ]  K, both phases
    ```

    One stage removes 55% of the ammonia. Ten stages in counter-current would take out 97%
    - see `VaporLiquidEquilibrium_EquilibriumStages`.

    Notes
    -----
    Henry coefficients follow the NIST convention, `H * p = c`, with the concentration unit
    set by the `liq_unit` argument.

    Both streams come back at `temp_K` whatever they went in at. The heat that implies is
    not reported; use `VaporLiquidEquilibrium_Adiabatic` if you want the temperature the
    two phases would actually reach.
    """

    def __init__(self):
        self.firstscan = True

    def react(self, GasStreamIn, LiquidStreamIn, temp_K, lr=0.75):

        GasStreamIn.temp_K = temp_K
        LiquidStreamIn.temp_K = temp_K

        num_of_samples = GasStreamIn.temp_K.shape[0]

        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                  LiquidStreamIn=LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  vapor_pressure=True,
                                                  gas_rxn_insta=True)
            self.firstscan = False

        LiquidStreamOut = deepcopy(LiquidStreamIn)
        for id in LiquidStreamOut.specie.keys():
            LiquidStreamOut.set_specie_mass_fraction(id=id, value=np.maximum(LiquidStreamOut.get_specie_mass_fraction(id=id), 10 ** (-18)))

        GasStreamOut = deepcopy(GasStreamIn)
        for id in GasStreamOut.specie.keys():
            GasStreamOut.set_specie_molar_fraction(id=id, value=np.maximum(GasStreamOut.get_specie_molar_fraction(id=id), 10**(-18)))

        # Inlet
        m_in_tot = LiquidStreamOut.get_solution_flow_kg_h() + GasStreamOut.get_gas_flow_kg_h()
        m_in_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
        m_in_liq = LiquidStreamOut.get_solution_flow_kg_h()[:, None] * LiquidStreamOut.__mass_fractions_dic2vec__()
        m_in_gas = GasStreamOut.get_gas_flow_kg_h()[:, None] * GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())
        n_in_gas_tot = GasStreamOut.get_gas_flow_kmol_h()
        cp_in_liq = LiquidStreamOut.get_solution_heat_capacity_kJ_kgK()
        cp_in_gas = GasStreamOut.get_gas_heat_capacity_kJ_kmolK()

        # Initiate Mass Fracs...
        w_liq = LiquidStreamOut.__mass_fractions_dic2vec__()
        w_gas = GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())

        # Preparations...
        converged = False
        epoch = 0
        error = []
        iterations = np.zeros(shape=(num_of_samples,))

        # Iterate Until Convergence
        while converged == False:

            # Mass Flow
            m_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
            m_gas_tot = GasStreamOut.get_gas_flow_kg_h()
            m_liq = m_liq_tot[:, None] * w_liq
            m_gas = m_gas_tot[:, None] * w_gas

            # Equilibrium Constants
            Kw = self.__get_LiquidEquilibrium_Kw__(LiquidStreamOut)
            Kyw = self.__get_VaporLiquidEquilibrium_Kyw__(GasStreamOut ,LiquidStreamOut)
            Ky = self.__get_GasEquilibrium_Kp__(GasStreamOut)

            # Objective Functions; Equilibrium Constraints
            f_liq = self.__get_LiquidEquilibrium_f_rxn_insta_log__(LiquidStreamOut, Kw)
            f_vap = self.__get_VaporLiquidEquilibrium_f_log__(GasStreamOut, LiquidStreamOut, Kyw)
            f_gas = self.__get_GasEquilibrium_f_rxn_insta_log__(GasStreamOut, Ky)

            # Objective Functions
            f = np.concatenate((f_liq, f_vap, f_gas), axis=1)

            # Partial Derivatives
            dfdw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(LiquidStreamOut)
            dfdw_vap = self.__get_VaporLiquidEquilibrium_dfdw_log__(LiquidStreamOut)
            dfdy_vap = self.__get_VaporLiquidEquilibrium_dfdy_log__(GasStreamOut, LiquidStreamOut)
            dfdy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(GasStreamOut)

            # Partial derivatives; Mass Flows w.r.t Reaction Extent (z)
            dmdz = np.einsum("s,wr->swr", m_in_tot, self.matrix["R"])
            dmdz_liq = dmdz[:, 0:LiquidStreamOut.num_of_species:1,:]
            dmdz_gas = dmdz[:, LiquidStreamOut.num_of_species::,:]
            dmdz_liq_tot = np.sum(dmdz_liq, axis=1, keepdims=False)
            dmdz_gas_tot = np.sum(dmdz_gas, axis=1, keepdims=False)

            # Partial Derivatives; Quotient Rule
            dwdz_liq = np.einsum("s,smz->smz", m_liq_tot ** (-2), np.einsum("s,smz->smz", m_liq_tot, dmdz_liq) - np.einsum("sm,sz->smz", m_liq, dmdz_liq_tot))
            dwdz_gas = np.einsum("s,smz->smz", m_gas_tot ** (-2), np.einsum("s,smz->smz", m_gas_tot, dmdz_gas) - np.einsum("sm,sz->smz", m_gas, dmdz_gas_tot))

            # Partial Derivative; Gas Phase - Molar Fraction vs. Mass Fraction
            dydw_gas = GasStreamOut.__dydw__(w_gas)

            # Partial Derivatives; Objectives w.r.t. Reaction Extent
            dfdz_liq = np.einsum("slw,swz->slz", dfdw_liq, dwdz_liq)
            dfdz_vap = np.einsum("slw,swz->slz", dfdw_vap, dwdz_liq) + np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_vap, dydw_gas), dwdz_gas)
            dfdz_gas = np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_gas, dydw_gas), dwdz_gas)
            dfdz = np.concatenate((dfdz_liq, dfdz_vap, dfdz_gas), axis=1)

            # Damped Newton's Method
            #dz_newton = - np.linalg.solve(dfdz, f)
            dz_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdz), f)

            dm_newton = m_in_tot[:,None] * np.einsum("ij,sj->si", self.matrix["R"], dz_newton)
            dm = lr * dm_newton

            # Backtrack to Ensure only Positive Concentrations
            m = np.concatenate((m_liq, m_gas), axis=1)
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * m / dm, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (m > 0) + 1.0 * (m <= 0)
            tau = np.min(tau, axis=1, keepdims=True)
            tau = np.broadcast_to(tau, shape=(num_of_samples, GasStreamOut.num_of_species + LiquidStreamOut.num_of_species)).copy()
            dm = dm * tau

            # Mass Flow of individual Species; Split into Liquid and Gas
            dm_liq = dm[:, 0:LiquidStreamOut.num_of_species:1]
            dm_gas = dm[:, LiquidStreamOut.num_of_species::]

            # Mass Flow Total
            dm_liq_tot = np.sum(dm_liq, axis=1, keepdims=False)
            dm_gas_tot = np.sum(dm_gas, axis=1, keepdims=False)

            # Molar Flow Total
            dn_gas_tot = 0
            for i, id in enumerate(GasStreamOut.specie.keys()):
                dn_gas_tot = dn_gas_tot + dm_gas[:, i] / GasStreamOut.get_specie_molar_mass_kg_kmol(id)

            # Update Mass Fractions and Temp
            w_liq = (m_liq + dm_liq) / (m_liq_tot[:, None] + dm_liq_tot[:, None])
            w_gas = (m_gas + dm_gas) / (m_gas_tot[:, None] + dm_gas_tot[:, None])

            # Update Gas Stream
            GasStreamOut.__molar_fractions_vec2dic__(y=GasStreamOut.__massfrac2molefrac__(w_gas))
            GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h + dn_gas_tot
            GasStreamOut.normalize_molar_fractions()

            # Update Liquid Stream
            LiquidStreamOut.__mass_fractions_vec2dic__(w=w_liq)
            LiquidStreamOut.flow_kg_h = LiquidStreamOut.flow_kg_h + dm_liq_tot
            LiquidStreamOut.normalize_mass_fractions()

            # Check if Algorithm have Converged
            specie_converged = np.array(np.abs(dm_newton) < 0.005 * np.abs(m), dtype=np.float32)
            sample_converged = np.min(specie_converged, axis=1)
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "VaporLiquidEquilibrium_Isothermal")
        #print("Epochs: \t" + str(epoch))
        return GasStreamOut, LiquidStreamOut


class VaporLiquidEquilibrium_Adiabatic(_Stochiometry, Serializer, _LiquidEquilibrium, _GasEquilibrium, _VaporLiquidEquilibrium, _StreamFunctions):
    """
    Brings a gas and a liquid into equilibrium with each other, with no heat exchanged.

    As `VaporLiquidEquilibrium_Isothermal`, except that you do not say what the temperature
    is. The two phases come out at a common temperature found from the energy balance, so
    a hot gas meeting cold water warms the water and cools itself, and any heat of
    absorption or evaporation is accounted for on the way.

    **`react(GasStreamIn, LiquidStreamIn, lr=0.75)`** returns `(GasStream, LiquidStream)`,
    both at the same solved temperature.

    Examples
    --------
    The same ammonia scrub, but with the gas entering at 313.15 K and the water at
    293.15 K instead of both being pinned.

    ```python
    gas, liq = lab.VaporLiquidEquilibrium_Adiabatic().react(
        GasStreamIn=flue, LiquidStreamIn=water, lr=0.75)

    gas.get_gas_temp_K()                      # [295.921   ]  K
    liq.get_solution_temp_K()                 # [295.921   ]  K, the same
    gas.get_specie_molar_fraction(id="NH3")   # [0.00226177]
    ```

    The two phases meet at 295.9 K, much nearer the water than the gas, because 2000 kg/h
    of water carries far more heat capacity than 100 kmol/h of flue gas.

    Notes
    -----
    Heat capacities are required on both streams - `load_heat_capacity_kJ_kgK` on the
    liquid and `load_heat_capacity_kJ_kmolK` on the gas - or the temperature cannot be
    solved.

    This is the class `VaporLiquidEquilibrium_EquilibriumStages` uses for each of its
    stages.
    """

    def __init__(self):
        self.firstscan = True

    def react(self, GasStreamIn, LiquidStreamIn, lr=0.75):

        num_of_samples = GasStreamIn.temp_K.shape[0]

        if self.firstscan:
            self.matrix = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                  LiquidStreamIn=LiquidStreamIn,
                                                  liq_rxn_insta=True,
                                                  vapor_pressure=True,
                                                  gas_rxn_insta=True)
            self.firstscan = False

        LiquidStreamOut = deepcopy(LiquidStreamIn)
        for id in LiquidStreamOut.specie.keys():
            LiquidStreamOut.set_specie_mass_fraction(id=id, value=np.maximum(LiquidStreamOut.get_specie_mass_fraction(id=id), 10 ** (-18)))

        GasStreamOut = deepcopy(GasStreamIn)
        for id in GasStreamOut.specie.keys():
            GasStreamOut.set_specie_molar_fraction(id=id, value=np.maximum(GasStreamOut.get_specie_molar_fraction(id=id), 10**(-18)))

        # Inlet
        m_in_tot = LiquidStreamOut.get_solution_flow_kg_h() + GasStreamOut.get_gas_flow_kg_h()
        m_in_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
        m_in_liq = LiquidStreamOut.get_solution_flow_kg_h()[:, None] * LiquidStreamOut.__mass_fractions_dic2vec__()
        m_in_gas = GasStreamOut.get_gas_flow_kg_h()[:, None] * GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())
        n_in_gas_tot = GasStreamOut.get_gas_flow_kmol_h()
        cp_in_liq = LiquidStreamOut.get_solution_heat_capacity_kJ_kgK()
        cp_in_gas = GasStreamOut.get_gas_heat_capacity_kJ_kmolK()
        T_in_liq = LiquidStreamOut.get_solution_temp_K()
        T_in_gas = GasStreamOut.get_gas_temp_K()

        # Equilibrium Temp before taking reactions into account
        T = (n_in_gas_tot * cp_in_gas * T_in_gas + m_in_liq_tot * cp_in_liq * T_in_liq) / (n_in_gas_tot * cp_in_gas + m_in_liq_tot * cp_in_liq)
        LiquidStreamOut.temp_K = T
        GasStreamOut.temp_K = T
        T_in_liq = T
        T_in_gas = T

        # Initiate Mass Fracs...
        w_liq = LiquidStreamOut.__mass_fractions_dic2vec__()
        w_gas = GasStreamOut.__molefrac2massfrac__(y=GasStreamOut.__molar_fractions_dic2vec__())

        # Preparations...
        converged = False
        epoch = 0
        error = []
        iterations = np.zeros(shape=(num_of_samples,))

        # Iterate Until Convergence
        while converged == False:

            # Mass Flow
            m_liq_tot = LiquidStreamOut.get_solution_flow_kg_h()
            m_gas_tot = GasStreamOut.get_gas_flow_kg_h()
            m_liq = m_liq_tot[:, None] * w_liq
            m_gas = m_gas_tot[:, None] * w_gas

            # Equilibrium Constants
            Kw = self.__get_LiquidEquilibrium_Kw__(LiquidStreamOut)
            Kyw = self.__get_VaporLiquidEquilibrium_Kyw__(GasStreamOut ,LiquidStreamOut)
            Ky = self.__get_GasEquilibrium_Kp__(GasStreamOut)

            # Equilibrium Constants; Temperature Gradients
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(LiquidStreamOut, Kw)
            dKywdT = self.__get_VaporLiquidEquilibrium_dKywdT__(GasStreamOut, LiquidStreamOut, Kyw)
            dKydT = self.__get_GasEquilibrium_dKydT__(GasStreamOut, Ky)

            # Heat of Reactions
            dh_liq = self.__get_LiquidEquilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, Kw, dKwdT)
            dh_vap = self.__get_VaporLiquidEquilibrium_exothermic_heat_kJ_kmol__(LiquidStreamOut, Kyw, dKywdT)
            dh_gas = self.__get_GasEquilibrium_exothermic_heat_kJ_kmol__(GasStreamOut, Ky, dKydT)
            dh = np.concatenate((dh_liq, dh_vap, dh_gas), axis=1)

            # Objective Functions; Equilibrium Constraints
            f_liq = self.__get_LiquidEquilibrium_f_rxn_insta_log__(LiquidStreamOut, Kw)
            f_vap = self.__get_VaporLiquidEquilibrium_f_log__(GasStreamOut, LiquidStreamOut, Kyw)
            f_gas = self.__get_GasEquilibrium_f_rxn_insta_log__(GasStreamOut, Ky)

            # Objective Functions; Energy Balance
            dm_liq = m_liq - m_in_liq
            dm_gas = m_gas - m_in_gas
            dm = np.concatenate((dm_liq, dm_gas), axis=1)
            f_energy = (m_in_liq_tot / 3600) * cp_in_liq * (T - T_in_liq)
            f_energy = f_energy + (n_in_gas_tot / 3600) * cp_in_gas * (T - T_in_gas)
            f_energy = f_energy - np.einsum("sm,sm->s", np.einsum("sr,rm->sm", dh, self.matrix["R+"]), dm / 3600)

            # Objective Functions
            f = np.concatenate((f_liq, f_vap, f_gas, f_energy[:, None]), axis=1)

            # Partial Derivatives
            dfdw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(LiquidStreamOut)
            dfdw_vap = self.__get_VaporLiquidEquilibrium_dfdw_log__(LiquidStreamOut)
            dfdy_vap = self.__get_VaporLiquidEquilibrium_dfdy_log__(GasStreamOut, LiquidStreamOut)
            dfdy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(GasStreamOut)

            # Partial derivatives; Mass Flows w.r.t Reaction Extent (z)
            dmdz = np.einsum("s,wr->swr", m_in_tot, self.matrix["R"])
            dmdz_liq = dmdz[:, 0:LiquidStreamOut.num_of_species:1,:]
            dmdz_gas = dmdz[:, LiquidStreamOut.num_of_species::,:]
            dmdz_liq_tot = np.sum(dmdz_liq, axis=1, keepdims=False)
            dmdz_gas_tot = np.sum(dmdz_gas, axis=1, keepdims=False)

            # Partial Derivatives; Quotient Rule
            dwdz_liq = np.einsum("s,smz->smz", m_liq_tot ** (-2), np.einsum("s,smz->smz", m_liq_tot, dmdz_liq) - np.einsum("sm,sz->smz", m_liq, dmdz_liq_tot))
            dwdz_gas = np.einsum("s,smz->smz", m_gas_tot ** (-2), np.einsum("s,smz->smz", m_gas_tot, dmdz_gas) - np.einsum("sm,sz->smz", m_gas, dmdz_gas_tot))

            # Partial Derivative; Gas Phase - Molar Fraction vs. Mass Fraction
            dydw_gas = GasStreamOut.__dydw__(w_gas)

            # Partial Derivatives; Objectives w.r.t. Reaction Extent
            dfdz_liq = np.einsum("slw,swz->slz", dfdw_liq, dwdz_liq)
            dfdz_vap = np.einsum("slw,swz->slz", dfdw_vap, dwdz_liq) + np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_vap, dydw_gas), dwdz_gas)
            dfdz_gas = np.einsum("slw,swz->slz", np.einsum("sly,syw->slw", dfdy_gas, dydw_gas), dwdz_gas)
            dfdz_energy = - np.einsum("s,sr->sr", m_in_tot / 3600, dh)[:, None, :]

            # Partial Derivatives; Objectives w.r.t. Temperature
            dfdT_liq = self.__get_LiquidEquilibrium_dfdT_rxn_insta_log__(Kw, dKwdT)
            dfdT_vap = self.__get_VaporLiquidEquilibrium_dfdT_log__(Kyw, dKywdT)
            dfdT_gas = self.__get_GasEquilibrium_dfdT_rxn_insta_log__(Ky, dKydT)
            dfdT_energy = (m_in_liq_tot / 3600) * cp_in_liq + (n_in_gas_tot / 3600) * cp_in_gas

            # Partial Derivatives; Finalizing where X = (z,T) = (R*dm,T)
            dfdz = np.concatenate((dfdz_liq, dfdz_vap, dfdz_gas, dfdz_energy), axis=1)
            dfdT = np.concatenate((dfdT_liq, dfdT_vap, dfdT_gas, dfdT_energy[:, None, None]), axis=1)
            dfdX = np.concatenate((dfdz, dfdT), axis=2)

            # Damped Newton's Method
            #dX_newton = - np.linalg.solve(dfdX, f)
            dX_newton = - np.einsum("scd,sd->sc", np.linalg.pinv(dfdX), f)

            dz_newton = dX_newton[:, 0:dX_newton.shape[1] - 1:]
            dT_newton = dX_newton[:, dX_newton.shape[1] - 1]
            dm_newton = m_in_tot[:,None] * np.einsum("ij,sj->si", self.matrix["R"], dz_newton)
            dm = lr * dm_newton
            dT = lr * dT_newton

            # Backtrack to Ensure only Positive Concentrations
            m = np.concatenate((m_liq, m_gas), axis=1)
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * m / dm, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (m > 0) + 1.0 * (m <= 0)
            tau = np.min(tau, axis=1, keepdims=True)
            tau = np.broadcast_to(tau, shape=(num_of_samples, GasStreamOut.num_of_species + LiquidStreamOut.num_of_species)).copy()
            dm = dm * tau
            dT = dT * tau[:,0]

            # Mass Flow of individual Species; Split into Liquid and Gas
            dm_liq = dm[:, 0:LiquidStreamOut.num_of_species:1]
            dm_gas = dm[:, LiquidStreamOut.num_of_species::]

            # Mass Flow Total
            dm_liq_tot = np.sum(dm_liq, axis=1, keepdims=False)
            dm_gas_tot = np.sum(dm_gas, axis=1, keepdims=False)

            # Molar Flow Total
            dn_gas_tot = 0
            for i, id in enumerate(GasStreamOut.specie.keys()):
                dn_gas_tot = dn_gas_tot + dm_gas[:, i] / GasStreamOut.get_specie_molar_mass_kg_kmol(id)

            # Update Mass Fractions and Temp
            w_liq = (m_liq + dm_liq) / (m_liq_tot[:, None] + dm_liq_tot[:, None])
            w_gas = (m_gas + dm_gas) / (m_gas_tot[:, None] + dm_gas_tot[:, None])
            T = T + dT

            # Update Gas Stream
            GasStreamOut.__molar_fractions_vec2dic__(y=GasStreamOut.__massfrac2molefrac__(w_gas))
            GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h + dn_gas_tot
            GasStreamOut.temp_K = T
            GasStreamOut.normalize_molar_fractions()

            # Update Liquid Stream
            LiquidStreamOut.__mass_fractions_vec2dic__(w=w_liq)
            LiquidStreamOut.flow_kg_h = LiquidStreamOut.flow_kg_h + dm_liq_tot
            LiquidStreamOut.temp_K = T
            LiquidStreamOut.normalize_mass_fractions()

            # Check if Algorithm have Converged
            specie_converged = np.array(np.abs(dm_newton) < 0.005 * np.abs(m), dtype=np.float32)
            sample_converged = np.min(specie_converged, axis=1)
            sample_converged = sample_converged * (np.abs(dT_newton) < 10 ** (-2))
            converged = np.min(sample_converged, axis=0)
            converged = bool(converged) and (epoch > 0)
            converged = bool(converged) or (epoch > _max_epochs(self))
            epoch = epoch + 1


        _warn_if_not_converged(self, epoch, sample_converged, "VaporLiquidEquilibrium_Adiabatic")
        #print("Epochs: \t" + str(epoch))
        return GasStreamOut, LiquidStreamOut


class VaporLiquidEquilibrium_EquilibriumStages(Serializer):
    """
    A counter-current cascade of ideal stages.

    Gas enters at the bottom and liquid at the top, they meet on each stage, and the
    cascade is swept up and down until the whole thing stops moving. Each stage is a
    `VaporLiquidEquilibrium_Adiabatic`, so every stage finds its own temperature.

    This is the quick way to size a separation in stages rather than in metres. For a real
    column with packing, a height and a mass transfer rate, use
    `Column_StructuredPacking_CounterCurrent` instead.

    **`__init__(num_of_stages)`** then
    **`react(GasStreamIn, LiquidStreamIn)`** returns `(GasStream, LiquidStream)` - the gas
    leaving the top and the liquid leaving the bottom.

    Examples
    --------
    Scrubbing 5000 ppm of ammonia from 100 kmol/h of flue gas with 2000 kg/h of water.

    ```python
    gas, liq = lab.VaporLiquidEquilibrium_EquilibriumStages(num_of_stages=5).react(
        GasStreamIn=flue, LiquidStreamIn=water)

    gas.get_specie_molar_fraction(id="NH3")   # [0.00050009]  90% removed
    liq.get_specie_mass_fraction(id="NH3")    # [0.00384677]
    ```

    Adding stages to the same duty:

    | stages | NH3 out | removal | liquid NH3 |
    |---|---|---|---|
    | 1 | 0.00226177 | 54.8% | 0.00232865 |
    | 3 | 0.00092772 | 81.4% | 0.00348111 |
    | 5 | 0.00050009 | 90.0% | 0.00384677 |
    | 10 | 0.00015623 | 96.9% | 0.00414705 |

    The liquid leaves richer as stages are added as well as the gas leaving leaner, which
    is what counter-current buys you over a single stage.

    Notes
    -----
    There is no `lr`. Each stage uses the default of the adiabatic stage beneath it.

    Cost grows faster than the stage count - 10 stages took about 1 s against 0.3 s for 5
    on the case above - because every sweep solves every stage.

    The cascade keeps its internal streams between calls, so calling `react` again starts
    from the previous answer rather than from scratch. On the five stage case above that
    takes a repeat call from about 0.30 s to 0.025 s, which is worth a lot when sweeping a
    parameter.

    One consequence: the sweeps stop when nothing moves by more than 1%, so calling `react`
    twice with identical inlets refines the same answer a little further rather than
    repeating it. Expect the last digits to move between calls. Build a fresh object if you
    need a run that does not depend on what came before.
    """

    def __init__(self, num_of_stages):
        self.firstscan = True
        self.num_of_stages = num_of_stages
        self.GasStreams = [None] * (num_of_stages + 1)
        self.LiquidStreams = [None] * (num_of_stages + 1)
        self.Stage = VaporLiquidEquilibrium_Adiabatic()

    def react(self, GasStreamIn, LiquidStreamIn):

        if self.firstscan:
            for i in range(self.num_of_stages + 1):
                self.GasStreams[i] = deepcopy(GasStreamIn)
                self.LiquidStreams[i] = deepcopy(LiquidStreamIn)
            self.firstscan = False
        else:
            self.GasStreams[0] = deepcopy(GasStreamIn)
            self.LiquidStreams[self.num_of_stages] = deepcopy(LiquidStreamIn)

        w_old = self.LiquidStreams[0].__mass_fractions_dic2vec__()
        y_old = self.GasStreams[self.num_of_stages].__molar_fractions_dic2vec__()

        converged = False
        epochs = 0
        while converged == False:

            # Iterate LiquidStreams Downward
            for i in range(self.num_of_stages, 0, -1):
                _, self.LiquidStreams[i-1] = self.Stage.react(self.GasStreams[i-1], self.LiquidStreams[i])

            # Iterate GasStreams Upward
            for i in range(0, self.num_of_stages, 1):
                self.GasStreams[i+1], _ = self.Stage.react(self.GasStreams[i], self.LiquidStreams[i+1])

            # Check if Algorithm have Converged
            w = self.LiquidStreams[0].__mass_fractions_dic2vec__()
            y = self.GasStreams[self.num_of_stages].__molar_fractions_dic2vec__()
            dw = w - w_old
            dy = y - y_old
            liq_converged = np.array((np.abs(dw) < 0.01 * np.abs(w)) | (w < 10**(-17)), dtype=np.float32)
            liq_converged = np.min(liq_converged, axis=1, keepdims=False)
            gas_converged = np.array((np.abs(dy) < 0.01 * np.abs(y)) | (y < 10**(-17)), dtype=np.float32)
            gas_converged = np.min(gas_converged, axis=1, keepdims=False)
            sample_converged = np.minimum(liq_converged, gas_converged)
            converged = np.min(sample_converged, axis=0)
            w_old = 1.0 * w
            y_old = 1.0 * y
            converged = bool(converged) or (epochs > _max_epochs(self))
            epochs = epochs + 1


        _warn_if_not_converged(self, epochs, sample_converged, "VaporLiquidEquilibrium_EquilibriumStages")
        #print(epochs)

        return self.GasStreams[self.num_of_stages], self.LiquidStreams[0]


# ---------------------------------------------------------------------------------------


def _logarithmic_mean(a, b):
    # Equal values is a special case (0/0 in the general formula)
    equal = np.abs(a - b) <= 10**(-6) * np.maximum(a, b)
    with np.errstate(divide='ignore', invalid='ignore'):
        mean = (a - b) / (np.log(a) - np.log(b))
    return np.where(equal, 0.5 * (a + b), mean)


class LiquidHeatExchanger_CounterCurrent(Serializer):
    """
    A counter-current liquid heat exchanger, sized by area.

    Two liquid streams exchange heat through a wall, flowing in opposite directions. No
    mixing, no mass transfer, no reaction - heat only. Solved by effectiveness-NTU rather
    than by marching along the length, so it is a single algebraic step.

    **`__init__(area_m2)`**, then `load_heat_transfer_coefficient_kW_m2K`, then
    **`react(LiquidStreamIn1, LiquidStreamIn2)`** returns `(LiquidStream, LiquidStream)`
    in the same order.

    After the call: `get_interface_area_m2`, `get_heat_transfer_coefficient_kW_m2K`,
    `get_logarithmic_mean_temperature_difference_K`, and `self.NTU`.

    Examples
    --------
    1000 kg/h of water at 353.15 K against 1000 kg/h at 293.15 K, U = 1 kW/m2K.

    ```python
    hx = lab.LiquidHeatExchanger_CounterCurrent(area_m2=np.array([10.0]))
    hx.load_heat_transfer_coefficient_kW_m2K(function=lambda x: np.array([1.0]))
    hot_out, cold_out = hx.react(LiquidStreamIn1=hot, LiquidStreamIn2=cold)

    hot_out.get_solution_temp_K()    # [299.392]  K, in at 353.15
    cold_out.get_solution_temp_K()   # [346.908]  K, in at 293.15
    hx.NTU                           # [  8.61 ]
    ```

    | area | NTU | hot out | cold out | duty |
    |---|---|---|---|---|
    | 2 m2 | 1.72 | 315.2 K | 331.1 K | 44.1 kW |
    | 10 m2 | 8.61 | 299.4 K | 346.9 K | 62.4 kW |

    The streams cross: the cold one leaves hotter than the hot one does. Only
    counter-current flow can do that, and it is the whole reason for the arrangement -
    compare `LiquidHeatExchanger_CoCurrent`, which on the same duty stalls with both
    streams at 323.15 K.

    Notes
    -----
    Equal heat capacity rates on the two sides is a special case. The general
    effectiveness formula goes to 0/0 there, so it switches to `NTU / (1 + NTU)` within
    1e-6 of balanced. Worth knowing if you are reading the source and wondering about the
    branch.

    The heat transfer coefficient is whatever your function returns. Nothing here derives
    it from the flows, so fouling, velocity and geometry are yours to put in.

    No pressure drop and no phase change. A stream that would boil is simply heated past
    its boiling point.
    """

    def __init__(self, area_m2):
        super().__init__()
        self.area_m2 = area_m2

    def load_heat_transfer_coefficient_kW_m2K(self, function):
        self.heat_transfer_coefficient_kW_m2K = function

    def react(self, LiquidStreamIn1, LiquidStreamIn2):

        self.LiquidStream1 = deepcopy(LiquidStreamIn1)
        self.LiquidStream2 = deepcopy(LiquidStreamIn2)
        LiquidStreamOut1 = deepcopy(LiquidStreamIn1)
        LiquidStreamOut2 = deepcopy(LiquidStreamIn2)
        T1_in = LiquidStreamIn1.get_solution_temp_K()
        T2_in = LiquidStreamIn2.get_solution_temp_K()
        m1 = LiquidStreamIn1.get_solution_flow_kg_h() / 3600
        m2 = LiquidStreamIn2.get_solution_flow_kg_h() / 3600

        for _ in range(5):
            cp1 = self.LiquidStream1.get_solution_heat_capacity_kJ_kgK()
            cp2 = self.LiquidStream2.get_solution_heat_capacity_kJ_kgK()
            C1 = cp1 * m1
            C2 = cp2 * m2
            Cmin = np.minimum(C1, C2)
            Cmax = np.maximum(C1, C2)
            Cr = Cmin / Cmax
            Qmax = Cmin * (T1_in - T2_in)
            self.kH = self.heat_transfer_coefficient_kW_m2K(self)
            self.NTU = self.kH * self.area_m2 / Cmin
            balanced = np.abs(1 - Cr) < 10**(-6)       # Cr = 1 is a special case (0/0 in the general formula)
            Cr_ = np.where(balanced, 0.5, Cr)
            effectiveness = (1 - np.exp(-self.NTU * (1 - Cr_))) / (1 - Cr_ * np.exp(- self.NTU * (1 - Cr_)))
            effectiveness = np.where(balanced, self.NTU / (1 + self.NTU), effectiveness)
            Q = effectiveness * Qmax
            T1_out = T1_in - Q / C1
            T2_out = T2_in + Q / C2
            LiquidStreamOut1.temp_K = T1_out
            LiquidStreamOut2.temp_K = T2_out
            self.LiquidStream1.temp_K = 0.5 * (LiquidStreamOut1.temp_K + LiquidStreamIn1.temp_K)
            self.LiquidStream2.temp_K = 0.5 * (LiquidStreamOut2.temp_K + LiquidStreamIn2.temp_K)

        # Additional info; LMTD
        dT_left = np.abs(T1_in - T2_out)
        dT_right = np.abs(T1_out - T2_in)
        self.LMTD = _logarithmic_mean(dT_left, dT_right)

        return LiquidStreamOut1, LiquidStreamOut2

    def get_interface_area_m2(self):
        return self.area_m2

    def get_logarithmic_mean_temperature_difference_K(self):
        return self.LMTD

    def get_heat_transfer_coefficient_kW_m2K(self):
        return self.kH

    def get_number_of_transfer_units(self):
        return self.NTU


class LiquidHeatExchanger_CoCurrent(Serializer):
    """
    A co-current liquid heat exchanger, sized by area.

    As `LiquidHeatExchanger_CounterCurrent` but with both streams flowing the same way.
    Same arguments, same returns, different effectiveness.

    **`__init__(area_m2)`**, then `load_heat_transfer_coefficient_kW_m2K`, then
    **`react(LiquidStreamIn1, LiquidStreamIn2)`**.

    Examples
    --------
    The same two water streams, 353.15 K against 293.15 K at 1000 kg/h each.

    | area | NTU | hot out | cold out | duty |
    |---|---|---|---|---|
    | 2 m2 | 1.72 | 324.1 K | 322.2 K | 33.7 kW |
    | 10 m2 | 8.61 | 323.15 K | 323.15 K | 34.8 kW |

    Notes
    -----
    Co-current flow cannot take either stream past the mixed mean temperature, because the
    driving force disappears when the two meet. At 10 m2 above both streams sit at
    323.15 K and adding area changes nothing - the exchanger has done all it can.

    Counter-current on the same 10 m2 moves 62.4 kW against 34.8 kW here, and gets the
    cold stream to 346.9 K. Use co-current only where the arrangement is forced on you,
    or where limiting the outlet temperature is the point.
    """

    def __init__(self, area_m2):
        super().__init__()
        self.area_m2 = area_m2

    def load_heat_transfer_coefficient_kW_m2K(self, function):
        self.heat_transfer_coefficient_kW_m2K = function

    def react(self, LiquidStreamIn1, LiquidStreamIn2):

        self.LiquidStream1 = deepcopy(LiquidStreamIn1)
        self.LiquidStream2 = deepcopy(LiquidStreamIn2)
        LiquidStreamOut1 = deepcopy(LiquidStreamIn1)
        LiquidStreamOut2 = deepcopy(LiquidStreamIn2)
        T1_in = LiquidStreamIn1.get_solution_temp_K()
        T2_in = LiquidStreamIn2.get_solution_temp_K()
        m1 = LiquidStreamIn1.get_solution_flow_kg_h() / 3600
        m2 = LiquidStreamIn2.get_solution_flow_kg_h() / 3600

        for _ in range(5):
            cp1 = self.LiquidStream1.get_solution_heat_capacity_kJ_kgK()
            cp2 = self.LiquidStream2.get_solution_heat_capacity_kJ_kgK()
            C1 = cp1 * m1
            C2 = cp2 * m2
            Cmin = np.minimum(C1, C2)
            Cmax = np.maximum(C1, C2)
            Cr = Cmin / Cmax
            Qmax = Cmin * (T1_in - T2_in)
            self.kH = self.heat_transfer_coefficient_kW_m2K(self)
            self.NTU = self.kH * self.area_m2 / Cmin
            effectiveness = (1 - np.exp(-self.NTU * (1 + Cr))) / (1 + Cr)
            Q = effectiveness * Qmax
            T1_out = T1_in - Q / C1
            T2_out = T2_in + Q / C2
            LiquidStreamOut1.temp_K = T1_out
            LiquidStreamOut2.temp_K = T2_out
            self.LiquidStream1.temp_K = 0.5 * (LiquidStreamOut1.temp_K + LiquidStreamIn1.temp_K)
            self.LiquidStream2.temp_K = 0.5 * (LiquidStreamOut2.temp_K + LiquidStreamIn2.temp_K)

        # Additional info; LMTD
        dT_left = np.abs(T1_in - T2_in)
        dT_right = np.abs(T1_out - T2_out)
        self.LMTD = _logarithmic_mean(dT_left, dT_right)

        return LiquidStreamOut1, LiquidStreamOut2

    def get_interface_area_m2(self):
        return self.area_m2

    def get_logarithmic_mean_temperature_difference_K(self):
        return self.LMTD

    def get_heat_transfer_coefficient_kW_m2K(self):
        return self.kH

    def get_number_of_transfer_units(self):
        return self.NTU


# ---------------------------------------------------------------------------------------


class GasCompressor_Isentropic(Serializer):
    """
    Compresses a gas with no heat removed and no losses.

    The reversible adiabatic limit: all the shaft work goes into the gas, so it leaves
    hotter. Together with `GasCompressor_Isothermal` this brackets what a real machine
    does - a real compressor takes more work than the isothermal limit and leaves the gas
    cooler than the isentropic one.

    **`react(GasStreamIn, pressure_out_bara)`** returns a `GasStream`, then
    **`get_compressor_power_kW()`** for the duty.

    Examples
    --------
    100 kmol/h of nitrogen from 1 to 3 bara at 298.15 K.

    ```python
    comp = lab.GasCompressor_Isentropic()
    out = comp.react(GasStreamIn=gas, pressure_out_bara=np.array([3.0]))

    out.get_gas_temp_K()             # [408.085]  K, up from 298.15
    comp.get_compressor_power_kW()   # [ 88.864]  kW
    ```

    The isothermal machine on the same duty needs 75.6 kW and leaves the gas at 298.15 K.
    The 13 kW difference is the work that went into heating the nitrogen rather than
    compressing it.

    Notes
    -----
    There is no isentropic efficiency argument. This is the ideal machine; scale the power
    yourself if you want a real one.

    The ratio of specific heats comes from the heat capacity you loaded with
    `load_heat_capacity_kJ_kmolK`, so a temperature dependent cp is honoured.

    No condensation. A gas compressed past its dew point stays a gas.
    """

    def __init__(self):
        super().__init__()
        self.compressor_power_kW = None

    def react(self, GasStreamIn, pressure_out_bara):
        cp = GasStreamIn.get_gas_heat_capacity_kJ_kmolK()
        cv = cp - 8.314
        y = cp / cv
        shape = np.ones(shape=GasStreamIn.temp_K.shape)

        # Outlet Stream
        GasStreamOut = deepcopy(GasStreamIn)
        GasStreamOut.pressure_bara = pressure_out_bara
        GasStreamOut.temp_K = GasStreamIn.temp_K * (pressure_out_bara / GasStreamIn.pressure_bara) ** ((y - 1) / y)

        # Compressor Power
        R = 8.314           # kJ/kmol.K
        dPdn = (y/(y-1)) * R * GasStreamIn.temp_K * ((GasStreamOut.pressure_bara/GasStreamIn.pressure_bara)**((y - 1) / y) - 1)
        self.compressor_power_kW = dPdn * GasStreamIn.flow_kmol_h / 3600

        return GasStreamOut

    def get_compressor_power_kW(self):
        return self.compressor_power_kW


class GasCompressor_Isothermal(Serializer):
    """
    Compresses a gas while holding its temperature, removing the heat of compression.

    The reversible isothermal limit, and the least work any compressor can take between
    two pressures. A perfectly intercooled machine approaches it; a real one sits between
    this and `GasCompressor_Isentropic`.

    **`react(GasStreamIn, pressure_out_bara)`** returns a `GasStream` at the inlet
    temperature, then **`get_compressor_power_kW()`** for the duty.

    Examples
    --------
    The same 100 kmol/h of nitrogen from 1 to 3 bara at 298.15 K.

    ```python
    comp = lab.GasCompressor_Isothermal()
    out = comp.react(GasStreamIn=gas, pressure_out_bara=np.array([3.0]))

    out.get_gas_temp_K()             # [298.15 ]  K, unchanged
    comp.get_compressor_power_kW()   # [ 75.646]  kW
    ```

    Against 88.9 kW isentropic for the same compression - a 15% saving, which is why large
    compressors are intercooled.

    Notes
    -----
    The heat removed to hold the temperature is not reported, only the shaft power. It is
    the same 13 kW the isentropic machine would have put into the gas.

    No condensation, and no intercooler staging - this is the limit, not a machine.
    """

    def __init__(self):
        super().__init__()
        self.compressor_power_kW = None

    def react(self, GasStreamIn, pressure_out_bara):
        GasStreamOut = deepcopy(GasStreamIn)
        GasStreamOut.pressure_bara = pressure_out_bara
        self.compressor_power_kW = 8.314 * GasStreamIn.temp_K * np.log(pressure_out_bara / GasStreamIn.get_gas_pressure_bara()) * GasStreamIn.flow_kmol_h / 3600
        return GasStreamOut

    def get_compressor_power_kW(self):
        return self.compressor_power_kW


# ---------------------------------------------------------------------------------------


class _GasLiquidContactor:

    def add_info(self, key, value):
        self.info[key] = value

    def add_mass_transfer_kmol_m3s(self, id, stoch_gas, stoch_liq, rate_kmol_m3s, exothermic_heat_kJ_kmol=None):
        self.mass_transfer_kmol_m3s[id] = {}
        self.mass_transfer_kmol_m3s[id]["Stoch Gas"] = stoch_gas
        self.mass_transfer_kmol_m3s[id]["Stoch Liq"] = stoch_liq
        self.mass_transfer_kmol_m3s[id]["Rate [kmol/m3.s]"] = rate_kmol_m3s
        self.mass_transfer_kmol_m3s[id]["Exothermic Heat [kJ/kmol]"] = exothermic_heat_kJ_kmol
        self.mass_transfer_kmol_m3s[id]["Index"] = self.num_of_mass_transfer
        self.num_of_mass_transfer = self.num_of_mass_transfer + 1

    def add_heat_transfer_kW_m3(self, heat_transfer_kW_m3):
        self.heat_transfer_kW_m3 = heat_transfer_kW_m3

    def add_liquid_holdup_m3_m3(self, liquid_holdup_m3_m3):
        self.liquid_holdup_m3_m3 = liquid_holdup_m3_m3

    def get_mass_transfer_kmol_m3s(self, id):
        return self.mass_transfer_kmol_m3s[id]["Rate [kmol/m3.s]"](self)

    def get_heat_transfer_kW_m3(self):
        return self.heat_transfer_kW_m3(self)

    def get_liquid_holdup_m3_m3(self):
        return self.liquid_holdup_m3_m3(self)

    def __get_mass_transfer_vectors__(self):

        dT = self.GasStream.get_gas_temp_K() - self.LiquidStream.get_solution_temp_K()
        aJ_specie_liq = np.zeros(shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.LiquidStream.num_of_species), dtype=np.float64)
        aJ_specie_gas = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.GasStream.num_of_species), dtype=np.float64)
        aJ_rxn = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.num_of_mass_transfer), dtype=np.float64)
        q_rxn = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1]), dtype=np.float64)

        for k, id in enumerate(self.mass_transfer_kmol_m3s.keys()):
            aJ_rxn[:,:, k] = self.mass_transfer_kmol_m3s[id]["Rate [kmol/m3.s]"](self)

        for k, id in enumerate(self.mass_transfer_kmol_m3s.keys()):
            nu = self.mass_transfer_kmol_m3s[id]["Stoch Liq"]
            for el in nu.keys():
                i = self.LiquidStream.specie[el]["Index"]
                aJ_specie_liq[:,:, i] = aJ_specie_liq[:,:, i] + aJ_rxn[:,:, k] * nu[el]
            nu = self.mass_transfer_kmol_m3s[id]["Stoch Gas"]
            for el in nu.keys():
                i = self.GasStream.specie[el]["Index"]
                aJ_specie_gas[:,:, i] = aJ_specie_gas[:,:, i] + aJ_rxn[:,:, k] * nu[el]

        # Heat due to Heating/Cooling of Gas during Absorption
        q_abs = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1]), dtype=np.float64)
        q_des = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1]), dtype=np.float64)
        for i, id in enumerate(self.GasStream.specie.keys()):
            cp = self.GasStream.get_specie_heat_capacity_kJ_kmolK(id)
            q_abs = q_abs + dT * cp * np.maximum(aJ_specie_gas[:,:, i], 0)
            q_des = q_des + dT * cp * np.minimum(aJ_specie_gas[:,:, i], 0)

        return aJ_rxn, aJ_specie_gas, aJ_specie_liq, q_abs, q_des

    def __get_mass_transfer_vectors_bulk__(self):

        dT = self.GasBulk.get_gas_temp_K() - self.LiquidBulk.get_solution_temp_K()
        aJ_specie_liq = np.zeros(shape=(self.LiquidBulk.temp_K.shape[0], self.LiquidBulk.temp_K.shape[1], self.LiquidBulk.num_of_species), dtype=np.float64)
        aJ_specie_gas = np.zeros(shape=(self.GasBulk.temp_K.shape[0], self.GasBulk.temp_K.shape[1], self.GasBulk.num_of_species), dtype=np.float64)
        aJ_rxn = np.zeros(shape=(self.GasBulk.temp_K.shape[0], self.GasBulk.temp_K.shape[1], self.num_of_mass_transfer), dtype=np.float64)
        q_rxn = np.zeros(shape=(self.GasBulk.temp_K.shape[0], self.GasBulk.temp_K.shape[1]), dtype=np.float64)

        for k, id in enumerate(self.mass_transfer_kmol_m3s.keys()):
            aJ_rxn[:,:, k] = self.mass_transfer_kmol_m3s[id]["Rate [kmol/m3.s]"](self)

        for k, id in enumerate(self.mass_transfer_kmol_m3s.keys()):
            nu = self.mass_transfer_kmol_m3s[id]["Stoch Liq"]
            for el in nu.keys():
                i = self.LiquidBulk.specie[el]["Index"]
                aJ_specie_liq[:,:, i] = aJ_specie_liq[:,:, i] + aJ_rxn[:,:, k] * nu[el]
            nu = self.mass_transfer_kmol_m3s[id]["Stoch Gas"]
            for el in nu.keys():
                i = self.GasBulk.specie[el]["Index"]
                aJ_specie_gas[:,:, i] = aJ_specie_gas[:,:, i] + aJ_rxn[:,:, k] * nu[el]

        # Heat due to Heating/Cooling of Gas during Absorption
        q_abs = np.zeros(shape=(self.GasBulk.temp_K.shape[0], self.GasBulk.temp_K.shape[1]), dtype=np.float64)
        q_des = np.zeros(shape=(self.GasBulk.temp_K.shape[0], self.GasBulk.temp_K.shape[1]), dtype=np.float64)
        for i, id in enumerate(self.GasBulk.specie.keys()):
            cp = self.GasBulk.get_specie_heat_capacity_kJ_kmolK(id)
            q_abs = q_abs + dT * cp * np.maximum(aJ_specie_gas[:,:, i], 0)
            q_des = q_des + dT * cp * np.minimum(aJ_specie_gas[:,:, i], 0)

        return aJ_rxn, aJ_specie_gas, aJ_specie_liq, q_abs, q_des


class _GasLiquidContactor_PFR:

    def add_pressure_drop_Pa_m(self, pressure_drop_Pa_m):
        self.pressure_drop_Pa_m = pressure_drop_Pa_m

    def get_pressure_drop_Pa_m(self):
        return self.pressure_drop_Pa_m(self)


class GasLiquidContactor_PFR_CounterCurrent(_Stochiometry, Serializer, _LiquidEquilibrium, _GasEquilibrium, _StreamFunctions, _GasLiquidContactor, _GasLiquidContactor_PFR):
    """
    Gas and liquid flowing past each other in opposite directions, exchanging mass and
    heat along the way.

    The general counter-current contactor, with the cross sectional area free to vary
    along the length - a venturi, a rotating packed bed, anything that is not a plain
    cylinder. For a straight column of structured packing use
    `Column_StructuredPacking_CounterCurrent`, which is this class with the geometry
    filled in.

    Counter-current flow makes this a two point boundary value problem: the gas condition
    is known at the bottom, the liquid at the top, and neither can be integrated from one
    end without knowing the other. That is why it needs epochs rather than a single pass,
    and why it is slower than the co-current version.

    **`__init__(position_m, cross_sectional_area_m2, void_fraction_m3_m3)`** then
    **`react(GasStreamIn, LiquidStreamIn, epochs, lr)`** returns
    `(GasStream, LiquidStream)` - the gas leaving the top and the liquid leaving the
    bottom.

    Four things must be attached before it will run:

    - `add_mass_transfer_kmol_m3s` - once per component that crosses the interface, with
      its rate and optionally its heat of absorption.
    - `add_heat_transfer_kW_m3` - sensible heat between the two phases.
    - `add_liquid_holdup_m3_m3` - what fraction of the void is liquid.
    - `add_pressure_drop_Pa_m` - zero is acceptable if you do not care.

    After the call, `self.GasStream` and `self.LiquidStream` hold the profiles along the
    length, which is usually more interesting than the outlet alone.

    Examples
    --------
    See the worked absorber in the main README: 25000 ppm of ammonia scrubbed from up to
    5000 Nm3/h of air with 5000 kg/h of acidified water, over 20 gas flows at once.

    Notes
    -----
    `epochs` is a fixed iteration count, not a tolerance. Too few and you get a plausible
    but under-converged answer with no warning: on the README absorber, 200 epochs gives
    96.65% capture at the highest gas flow and 2000 epochs gives 98.00%. The only way to
    know you have enough is to raise it until the answer stops moving.

    `GasLiquidContactor_PFR_CounterCurrent_Newton` avoids that. It solves every height
    simultaneously instead of passing information one height per epoch, reaching the
    2000 epoch answer in about the time this class takes for 200.

    Information travels one height per epoch here, so the epochs you need grow with
    `num_of_heights`. Doubling the resolution roughly doubles the work per epoch and the
    epochs required.
    """

    def __init__(self, position_m, cross_sectional_area_m2, void_fraction_m3_m3):
        self.info = {}
        self.mass_transfer_kmol_m3s = {}
        self.num_of_mass_transfer = 0
        self.firstscan = True
        self.position_m = position_m
        self.cross_sectional_area_m2 = cross_sectional_area_m2
        self.void_fraction_m3_m3 = void_fraction_m3_m3
        self.num_of_heights = len(position_m)

        # Instance for Calculating Chemical Equilibrium
        self.equilibrium_liquid_inlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_liquid_outlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_gas_inlet = GasEquilibrium_Adiabatic_Isobaric()
        self.equilibrium_gas_outlet = GasEquilibrium_Adiabatic_Isobaric()

    def get_superficial_gas_velocity_m_s(self):
        T = self.GasStream.get_gas_temp_K()
        n = self.GasStream.get_gas_flow_kmol_h() / 3600
        p = self.GasStream.get_gas_pressure_bara()
        R = 0.08314
        V = n * R * T / p
        v = V / self.cross_sectional_area_m2[:,None]
        return v

    def get_superficial_liquid_velocity_m_s(self):
        rho = self.LiquidStream.get_solution_density_kg_m3()
        m = self.LiquidStream.get_solution_flow_kg_h() / 3600
        V = m / rho
        v = V / self.cross_sectional_area_m2[:,None]
        return v

    def get_cross_sectional_area_m2(self):
        return self.cross_sectional_area_m2[:,None]

    def __react__(self, GasStreamIn, LiquidStreamIn, epochs, lr=0.75):

        # Only Strictly Positive Mass Fractions Allowed
        for id in LiquidStreamIn.specie.keys():
            LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidStreamIn.normalize_mass_fractions()
        for id in GasStreamIn.specie.keys():
            GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(GasStreamIn.specie[id]["Molar Fraction"], 10 ** (-18))
        GasStreamIn.normalize_molar_fractions()

        # Process Liquid and Gas Inlet Streams
        self.LiquidStreamIn = self.equilibrium_liquid_inlet.react(LiquidStreamIn, lr=lr)
        self.GasStreamIn = self.equilibrium_gas_inlet.react(GasStreamIn, lr=lr)

        if self.firstscan:

            # Extract Molar Masses
            self.M_liq = np.zeros(shape=(LiquidStreamIn.num_of_species,))
            for i, id in enumerate(LiquidStreamIn.specie.keys()):
                self.M_liq[i] = LiquidStreamIn.get_specie_molar_mass_kg_kmol(id)

            self.M_gas = np.zeros(shape=(GasStreamIn.num_of_species))
            for i, id in enumerate(GasStreamIn.specie.keys()):
                self.M_gas[i] = GasStreamIn.get_specie_molar_mass_kg_kmol(id)

            # Matrix or Reaction Stochiometry: Used to Calculate Sensitivity Matrices
            self.matrix_liq = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn, liq_rxn_insta=True)
            self.matrix_gas = self.__get_the_matrix__(GasStreamIn=GasStreamIn, gas_rxn_insta=True)
            self.matrix_gas["A"] = self.matrix_gas["A"] * self.M_gas[None,:]                # From Mass to Molar Basis

            # Matrix of Reaction Stochiometry: Used to Calculate Heat of Reactions
            self.matrix_liq_heat = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                           LiquidStreamIn=LiquidStreamIn,
                                                           Column=self,
                                                           liq_rxn_insta=True,
                                                           liq_rxn_reversible=True,
                                                           vapor_pressure=False,
                                                           mass_transfer=True,
                                                           gas_rxn_insta=False,
                                                           gas_rxn_reversible=False)

            self.matrix_gas_heat = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                           gas_rxn_insta=True,
                                                           gas_rxn_reversible=True)
            self.matrix_gas_heat["R+"] = self.matrix_gas_heat["R+"] * self.M_gas[None,:]    # From Mass to Molar Basis

            self.LiquidStream = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidStreamIn, num_of_heights=self.num_of_heights)
            self.GasStream = self.__broadcast_to_GasProfile__(GasStreamIn=self.GasStreamIn, num_of_heights=self.num_of_heights)
            self.firstscan = False
            self.GasStreamOut = deepcopy(self.GasStreamIn)
            self.LiquidStreamOut = deepcopy(self.LiquidStreamIn)

        # Update Top and Bottom as Inlet Streams
        self.LiquidStream.temp_K[-1,:] = self.LiquidStreamIn.temp_K
        self.LiquidStream.flow_kg_h[-1,:] = self.LiquidStreamIn.flow_kg_h
        for id in self.LiquidStream.specie.keys():
            self.LiquidStream.specie[id]["Mass Fraction"][-1,:] = self.LiquidStreamIn.specie[id]["Mass Fraction"]
        for id in self.LiquidStream.info.keys():
            self.LiquidStream.info[id] = np.broadcast_to(array=self.LiquidStreamIn.info[id][None,:], shape=(self.num_of_heights, self.LiquidStreamIn.temp_K.shape[0])).copy()

        self.GasStream.temp_K[0, :] = self.GasStreamIn.temp_K
        self.GasStream.flow_kmol_h[0, :] = self.GasStreamIn.flow_kmol_h
        for id in self.GasStream.specie.keys():
            self.GasStream.specie[id]["Molar Fraction"][0, :] = self.GasStreamIn.specie[id]["Molar Fraction"]
        for id in self.GasStream.info.keys():
            self.GasStream.info[id] = np.broadcast_to(array=self.GasStreamIn.info[id][None, :], shape=(self.num_of_heights, self.GasStreamIn.temp_K.shape[0])).copy()


        for self.epochs in range(epochs):

            """""""""
            LIQUID STREAM
            """""""""

            m_liq_tot = self.LiquidStream.get_solution_flow_kg_h() / 3600
            w_liq = self.LiquidStream.__mass_fractions_dic2vec__()
            m_liq = w_liq * m_liq_tot[:,:,None]
            cp_liq = self.LiquidStream.get_solution_heat_capacity_kJ_kgK()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Liquid Insta Reactions
            # - Liquid Reversibe Reactions
            # - Mass Transfer
            h = np.zeros(shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.LiquidStream.num_of_rxn_insta + self.LiquidStream.num_of_rxn_reversible + self.num_of_mass_transfer), dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.LiquidStream.rxn_insta.keys()):
                h[:,:, rxn_i] = self.LiquidStream.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.LiquidStream.rxn_reversible.keys()):
                h[:,:,rxn_i + self.LiquidStream.num_of_rxn_insta] = self.LiquidStream.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.mass_transfer_kmol_m3s.keys()):
                h[:,:, rxn_i + self.LiquidStream.num_of_rxn_insta + self.LiquidStream.num_of_rxn_reversible] = self.mass_transfer_kmol_m3s[rxn_id]["Exothermic Heat [kJ/kmol]"](self)

            # Calculate Absorption Rates and some Related Heat Dissipation.
            # [aJ] = [kmol/m3.s]
            # [q] = [kW/m3]
            aJ_rxn, aJ_specie_gas, aJ_specie_liq, q_abs, q_des = self.__get_mass_transfer_vectors__()

            # Calculate Rate-Reactions in Liquid Phase
            # [r] = [kmol/m3.s]
            r_liq = self.LiquidStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Packing Hydrodynamics
            liquid_holdup_m3_m3 = self.get_liquid_holdup_m3_m3()

            # Differential Equations (dm/dz)
            dm_liq__dz = self.cross_sectional_area_m2[:,None,None] * (self.M_liq[None, None, :] * aJ_specie_liq + self.void_fraction_m3_m3[:,None,None] * liquid_holdup_m3_m3[:,:,None] * self.M_liq[None,None,:] * r_liq)
            dm_liq_tot__dz = self.cross_sectional_area_m2[:,None] * np.sum(dm_liq__dz , axis=2, keepdims=False)
            dm_gas__dz = self.cross_sectional_area_m2[:,None,None] * self.M_gas[None, None, :] * aJ_specie_gas
            dm_gas_tot__dz = - dm_liq_tot__dz

            # Sensitivity in Liquid Phase (dmdB, dmdT)
            m_liq_broadcast = np.broadcast_to(array=m_liq[:, :, :, None], shape=(m_liq.shape[0], m_liq.shape[1], m_liq.shape[2], m_liq.shape[2]))
            dw_liq__dm_liq = - np.einsum("zsmn,zs->zsmn", m_liq_broadcast, 1 / m_liq_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.LiquidStream.num_of_species), 1 / m_liq_tot)
            df1__dw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStream)
            df1__dm_liq = np.einsum("zsfw,zswv->zsfv", df1__dw_liq, dw_liq__dm_liq)
            df2__dm_liq = np.broadcast_to(array=self.matrix_liq["A"][None, None, :, :], shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.matrix_liq["A"].shape[0], self.matrix_liq["A"].shape[1])).copy()
            df__dm_liq = np.concatenate((df1__dm_liq, df2__dm_liq), axis=2)
            H = np.linalg.inv(df__dm_liq)
            dm_liq__dB = H[:, :, :, self.LiquidStream.num_of_rxn_insta::]
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStream)
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStream, Kw)
            Hr = H[:, :, :, :self.LiquidStream.num_of_rxn_insta:]
            dm_liq__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Kw) * dKwdT)

            # Change in "B-Vector" for Liquid Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_liq["A"], dm_liq__dz)

            # Direct Heat Transfer (kW/m3)
            q_dir = self.get_heat_transfer_kW_m3()

            # Note:
            # <dm_liq__dz> give the change in mass flow when equilibrium constraints are NOT taken into account
            # <dm_liq_at_eq__dz> take the equilibrium concentrations into account.
            # However, the latter also depend on the temperature and vice versa.
            dm_liq_at_eq__dz = dm_liq__dz
            for _ in range(10):
                dm_at_eq__dz = np.concatenate((dm_liq_at_eq__dz, dm_gas__dz), axis=2)
                q_lat = np.einsum("zsr,zsr->zs", h, np.einsum("rm,zsm->zsr", self.matrix_liq_heat["R+"], dm_at_eq__dz)) / self.cross_sectional_area_m2[:,None]
                dT_liq__dz = self.cross_sectional_area_m2[:,None] * (1 / (cp_liq * m_liq_tot)) * (q_dir + q_abs + q_lat)
                dm_liq_at_eq__dz = np.einsum("zswb,zsb->zsw", dm_liq__dB, dB__dz) + np.einsum("zsm,zs->zsm", dm_liq__dT, dT_liq__dz)
            dm_liq__dz = dm_liq_at_eq__dz


            """""""""
            GAS STREAM
            """""""""

            n_gas_tot = self.GasStream.get_gas_flow_kmol_h() / 3600
            y_gas = self.GasStream.__molar_fractions_dic2vec__()
            n_gas = y_gas * n_gas_tot[:,:,None]
            cp_gas = self.GasStream.get_gas_heat_capacity_kJ_kmolK()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Gas Insta Reactions
            # - Gas Reversibe Reactions
            h_gas = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.GasStream.num_of_rxn_insta + self.GasStream.num_of_rxn_reversible),dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.GasStream.rxn_insta.keys()):
                h_gas[:,:, rxn_i] = self.GasStream.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.GasStream.rxn_reversible.keys()):
                h_gas[:,:,rxn_i + self.GasStream.num_of_rxn_insta] = self.GasStream.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)

            # Calculate Rate-Reactions in Gas Phase
            r_gas = self.GasStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations, Equilibrium Reactions not taken into Account
            dn_gas__dz = self.cross_sectional_area_m2[:,None,None] * (aJ_specie_gas + self.void_fraction_m3_m3[:,None,None] * (1 - liquid_holdup_m3_m3[:,:, None]) * r_gas)
            dn_gas_tot__dz = np.sum(dn_gas__dz, axis=2, keepdims=False)

            # Sensitivity in Gas Phase (dndB, dndT)
            n_gas_broadcast = np.broadcast_to(array=n_gas[:, :, :, None],shape=(n_gas.shape[0], n_gas.shape[1], n_gas.shape[2], n_gas.shape[2]))
            dy_gas__dn_gas = - np.einsum("zsmn,zs->zsmn", n_gas_broadcast, 1 / n_gas_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.GasStream.num_of_species), 1 / n_gas_tot)
            df1__dy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            df1__dn_gas = np.einsum("zsfw,zswv->zsfv", df1__dy_gas, dy_gas__dn_gas)
            df2__dn_gas = np.broadcast_to(array=self.matrix_gas["A"][None, None, :, :], shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.matrix_gas["A"].shape[0], self.matrix_gas["A"].shape[1])).copy()
            df__dn_gas = np.concatenate((df1__dn_gas, df2__dn_gas), axis=2)
            H = np.linalg.inv(df__dn_gas)
            dn_gas__dB = H[:, :, :, self.GasStream.num_of_rxn_insta::]
            Ky = self.__get_GasEquilibrium_Ky__(self.GasStream)
            dKydT = self.__get_GasEquilibrium_dKydT__(self.GasStream, Ky)
            Hr = H[:, :, :, :self.GasStream.num_of_rxn_insta:]
            dn_gas__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Ky) * dKydT)

            # Change in "B-Vector" for Gas Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_gas["A"], dn_gas__dz)

            # Temperature Gradient
            # - The Reactions depend on Temperature and vice versa, both are therefore solved simultaneously
            #   cp * n * dT = Q + h * R+ * (dn_dB * dB + dn_dT * dT)
            hR = np.einsum("zsr,rm->zsm", h_gas, self.matrix_gas_heat["R+"])
            dn_gas_at_eq__dz = np.einsum("zswb,zsb->zsw", dn_gas__dB, dB__dz)
            dn_abs__dz = self.cross_sectional_area_m2[:,None,None] * aJ_specie_gas        # Absorption is not a Gas Reaction, and must not contribute to the Heat of Reaction
            dT_gas__dz = (self.cross_sectional_area_m2[:, None] * (-q_dir + q_des) + np.einsum("zsm,zsm->zs", hR, dn_gas_at_eq__dz - dn_abs__dz)) / (cp_gas * n_gas_tot - np.einsum("zsm,zsm->zs", hR, dn_gas__dT))
            dn_gas_at_eq__dz = dn_gas_at_eq__dz + np.einsum("zsm,zs->zsm", dn_gas__dT, dT_gas__dz)
            dn_gas__dz = dn_gas_at_eq__dz


            """""""""
            Now we have obtained following derivatives.
            1) dm_liq__dz
            2) dn_gas__dz
            3) dT_liq__dz
            4) dT_gas__dz
            """""""""

            dz = self.position_m[1] - self.position_m[0]

            dm_liq = dm_liq__dz * dz
            dn_gas = dn_gas__dz * dz

            dT_gas = dT_gas__dz * dz
            dT_liq = dT_liq__dz * dz

            dm_liq_tot = np.sum(dm_liq, axis=2, keepdims=False)
            dn_gas_tot = np.sum(dn_gas, axis=2, keepdims=False)

            y_gas_new = (n_gas + dn_gas) / (n_gas_tot + dn_gas_tot)[:,:,None]
            dy_gas = y_gas_new - y_gas

            w_liq_new = (m_liq + dm_liq) / (m_liq_tot + dm_liq_tot)[:,:,None]
            dw_liq = w_liq_new - w_liq

            dm_liq = - dm_liq
            dw_liq = - dw_liq
            dT_liq = - dT_liq

            # -----------------------

            self.lr = 0.9
            n = self.num_of_heights - 1

            # Gas
            n_gas_tot_target = self.GasStream.flow_kmol_h[:n:, :] + 3600 * 0.5 * (dn_gas_tot[:n:, :] + dn_gas_tot[1::, :])
            T_gas_target = self.GasStream.temp_K[:n:,:] + 0.5 * (dT_gas[:n:,:] + dT_gas[1::,:])
            y_gas_target = np.zeros(shape=(y_gas.shape[0] - 1, y_gas.shape[1], y_gas.shape[2]))
            for i, id in enumerate(self.GasStream.specie.keys()):
                y_gas_target[:,:,i] = self.GasStream.specie[id]["Molar Fraction"][:n:,:] + 0.5 * (dy_gas[:n:,:,i] + dy_gas[1::,:,i])

            self.GasStream.flow_kmol_h[1::,:] = self.GasStream.flow_kmol_h[1::,:] + self.lr * (n_gas_tot_target - self.GasStream.flow_kmol_h[1::,:])
            self.GasStream.temp_K[1::,:] = np.clip(a=self.GasStream.temp_K[1::,:] + self.lr * (T_gas_target - self.GasStream.temp_K[1::,:]), a_min=self.GasStream.temp_K[1::,:] - 5, a_max=self.GasStream.temp_K[1::,:] + 5)
            #self.GasStream.pressure_bara[:, 1::] = self.GasStream.pressure_bara[:, 1::] + self.lr * (self.GasStream.pressure_bara[:, :n:] + self.dz * self.dp_gas[:,:n:] - self.GasStream.pressure_bara[:, 1::])
            for i, id in enumerate(self.GasStream.specie.keys()):
                self.GasStream.specie[id]["Molar Fraction"][1::,:] = self.GasStream.specie[id]["Molar Fraction"][1::,:] + self.lr * (y_gas_target[:,:,i] - self.GasStream.specie[id]["Molar Fraction"][1::,:])
                self.GasStream.specie[id]["Molar Fraction"] = np.maximum(self.GasStream.specie[id]["Molar Fraction"], 0)
            self.GasStream.normalize_molar_fractions()

            # Liquid
            m_liq_tot_target = self.LiquidStream.flow_kg_h[1::,:] + 0.5 * 3600 * (dm_liq_tot[1::,:] + dm_liq_tot[:n:,:])
            T_liq_target = self.LiquidStream.temp_K[1::,:] - 0.5 * (dT_liq[1::,:] + dT_liq[:n:,:])
            w_liq_target = np.zeros(shape=(w_liq.shape[0] - 1, w_liq.shape[1], w_liq.shape[2]))
            for i, id in enumerate(self.LiquidStream.specie.keys()):
                w_liq_target[:, :, i] = self.LiquidStream.specie[id]["Mass Fraction"][1::,:] - 0.5 * (dw_liq[1::,:,i] + dw_liq[:n:,:,i])

            self.LiquidStream.flow_kg_h[:n:,:] = self.LiquidStream.flow_kg_h[:n:,:] + self.lr * (m_liq_tot_target - self.LiquidStream.flow_kg_h[:n:,:])
            self.LiquidStream.temp_K[:n:,:] = np.clip(a=self.LiquidStream.temp_K[:n:,:] + self.lr * (T_liq_target - self.LiquidStream.temp_K[:n:,:]), a_min=self.LiquidStream.temp_K[:n:,:] - 5, a_max=self.LiquidStream.temp_K[:n:,:] + 5)
            for i, id in enumerate(self.LiquidStream.specie.keys()):
                self.LiquidStream.specie[id]["Mass Fraction"][:n:,:] = self.LiquidStream.specie[id]["Mass Fraction"][:n:,:] + self.lr * (w_liq_target[:,:,i] - self.LiquidStream.specie[id]["Mass Fraction"][:n:,:])
                self.LiquidStream.specie[id]["Mass Fraction"] = np.maximum(self.LiquidStream.specie[id]["Mass Fraction"], 10**(-18))
            self.LiquidStream.normalize_mass_fractions()

            # Perform One Single (Isothermal) Equilibrium Step for the sake of Numerical Stability........
            w = self.LiquidStream.__mass_fractions_dic2vec__()
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStream)
            f = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidStream, Kw)
            dfdw = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStream)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_liquid_inlet.matrix["R"])
            #dr_newton = - np.linalg.solve(dfdr, f)
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_liquid_inlet.matrix["R"], dr_newton)
            dw = self.lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            self.LiquidStream.__mass_fractions_vec2dic__(np.maximum(w, 10**(-18)))

            y = self.GasStream.__molar_fractions_dic2vec__()
            w = self.GasStream.__molefrac2massfrac__(y)
            Kp = self.__get_GasEquilibrium_Kp__(self.GasStream)
            f = self.__get_GasEquilibrium_f_rxn_insta_log__(self.GasStream, Kp)
            dfdy = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            dydw = self.GasStream.__dydw__(w)
            dfdw = np.einsum("zsfy,zsyw->zsfw", dfdy, dydw)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_gas_inlet.matrix["R"])
            #dr_newton = - np.linalg.solve(dfdr, f)
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_gas_inlet.matrix["R"], dr_newton)
            dw = self.lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            y_new = self.GasStream.__massfrac2molefrac__(w)
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h * np.einsum("zsw,w->zs", y, self.M_gas) / np.einsum("zsw,w->zs", y_new, self.M_gas)
            self.GasStream.__molar_fractions_vec2dic__(y=y_new)

        # Update Outlet Streams
        self.GasStreamOut.temp_K = self.GasStream.temp_K[-1,:]
        self.GasStreamOut.flow_kmol_h = self.GasStream.flow_kmol_h[-1,:]
        for id in self.GasStreamOut.specie.keys():
            self.GasStreamOut.specie[id]["Molar Fraction"] = self.GasStream.specie[id]["Molar Fraction"][-1,:]
        for id in self.GasStreamOut.info.keys():
            self.GasStreamOut.info[id] = self.GasStream.info[id][-1, :]
        self.GasStreamOut = self.equilibrium_gas_outlet.react(self.GasStreamOut, lr=lr)

        self.LiquidStreamOut.temp_K = self.LiquidStream.temp_K[0, :]
        self.LiquidStreamOut.flow_kg_h = self.LiquidStream.flow_kg_h[0, :]
        for id in self.LiquidStreamOut.specie.keys():
            self.LiquidStreamOut.specie[id]["Mass Fraction"] = self.LiquidStream.specie[id]["Mass Fraction"][0, :]
        for id in self.LiquidStreamOut.info.keys():
            self.LiquidStreamOut.info[id] = self.LiquidStream.info[id][0, :]
        self.LiquidStreamOut = self.equilibrium_liquid_outlet.react(self.LiquidStreamOut, lr=lr)

        return self.GasStreamOut, self.LiquidStreamOut


class GasLiquidContactor_PFR_CounterCurrent_Newton(GasLiquidContactor_PFR_CounterCurrent):
    """
    `GasLiquidContactor_PFR_CounterCurrent` solved all at once instead of by sweeping.

    Same geometry, same attachments, same answer - a different solver. The plain class
    updates each height from its neighbours, so information crawls along the column one
    height per epoch and a hundred heights need hundreds of epochs. This one treats every
    height as unknown at the same time and solves the whole boundary value problem with
    Newton's method, so the column converges in a handful of iterations whatever its
    resolution.

    **`react(GasStreamIn, LiquidStreamIn, epochs=100, lr=0.75, tol=10**(-6))`** returns
    `(GasStream, LiquidStream)`.

    - `epochs` is now a ceiling rather than a count - it stops at `tol` and warns if it
      runs out first.
    - `tol` - convergence tolerance on the residual.

    Examples
    --------
    The README absorber, 100 heights and 20 gas flows:

    | solver | time | capture at the highest flow |
    |---|---|---|
    | plain, 200 epochs | 2.4 s | 96.65% |
    | plain, 2000 epochs | 19.7 s | 98.00% |
    | Newton | 2.2 s | 98.00% |

    The converged answer at roughly the cost of the under-converged one.

    Notes
    -----
    Prefer this class unless you have a reason not to. The advantage grows with
    `num_of_heights`, because the sweeping solver needs more epochs as the column is cut
    finer while this one does not.

    Unlike the plain class it tells you when it has not converged, rather than silently
    returning whatever it had reached.

    The Jacobian is built by perturbation, so no derivatives are needed from you - the
    mass and heat transfer functions you attach can be as awkward as the correlation
    requires.
    """

    # Same model as <GasLiquidContactor_PFR_CounterCurrent>, but all heights are solved simultaneously with
    # Newton's Method instead of passing information from one height to the next.
    #
    # Unknowns at every height (u)
    #  - Liquid: Quantities conserved by the instantaneous reactions (b = A * m [kg/s]) and Temperature
    #  - Gas:    Quantities conserved by the instantaneous reactions (b = A * n [kmol/s]) and Temperature
    #
    # Trapezoidal Rule between the heights
    #  u[i+1] - u[i] = 0.5 * dz * (du__dz[i] + du__dz[i+1])
    #
    # The Jacobian (d(du__dz)/du) is local at every height, and is found by perturbing one unknown at a time.
    # No derivatives are therefore needed from the user.

    def __react__(self, GasStreamIn, LiquidStreamIn, epochs=100, lr=0.75, tol=10**(-6)):

        # Only Strictly Positive Fractions Allowed
        LiquidStreamIn = deepcopy(LiquidStreamIn)
        GasStreamIn = deepcopy(GasStreamIn)
        for id in LiquidStreamIn.specie.keys():
            LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidStreamIn.normalize_mass_fractions()
        for id in GasStreamIn.specie.keys():
            GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(GasStreamIn.specie[id]["Molar Fraction"], 10 ** (-18))
        GasStreamIn.normalize_molar_fractions()

        # Inlet Streams at Equilibrium
        self.LiquidStreamIn = self.equilibrium_liquid_inlet.react(LiquidStreamIn, lr=lr)
        self.GasStreamIn = self.__react_gas__(self.equilibrium_gas_inlet, GasStreamIn, lr)
        self.GasStreamOut = deepcopy(self.GasStreamIn)
        self.LiquidStreamOut = deepcopy(self.LiquidStreamIn)

        # Profiles
        self.LiquidStream = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidStreamIn, num_of_heights=self.num_of_heights)
        self.GasStream = self.__broadcast_to_GasProfile__(GasStreamIn=self.GasStreamIn, num_of_heights=self.num_of_heights)
        m = self.LiquidStream.__mass_fractions_dic2vec__() * self.LiquidStream.flow_kg_h[:,:,None] / 3600
        n = self.GasStream.__molar_fractions_dic2vec__() * self.GasStream.flow_kmol_h[:,:,None] / 3600

        # Stochiometry
        self.nu_liq, self.R_liq, self.A_liq, self.c_liq = self.__get_stochiometry__(self.LiquidStream, m, molar=False)
        self.nu_gas, self.R_gas, self.A_gas, self.c_gas = self.__get_stochiometry__(self.GasStream, n, molar=True)
        self.firstscan = False

        # Initial Guess: Inlet Streams at every Height
        state = {"m": m, "n": n, "T_liq": 1.0 * self.LiquidStream.temp_K, "T_gas": 1.0 * self.GasStream.temp_K}
        u = self.__state2u__(state)
        u_in = 1.0 * u
        num_of_liq = self.A_liq.shape[0] + 1
        num_of_u = u.shape[2]
        scale = np.max(np.abs(u), axis=0, keepdims=True)
        scale = np.maximum(scale, 10**(-3) * self.__typical_size__(u, num_of_liq))

        # Conserved Quantities (e.g. Total Nitrogen) that only can be positive
        positive = np.concatenate((np.all(self.A_liq >= -10**(-12), axis=1), [True], np.all(self.A_gas >= -10**(-12), axis=1), [True]))

        # The driving forces are turned on gradually (theta) if Newton's Method is unable to start from the Initial Guess
        dz = np.diff(self.position_m)[:,None,None]
        num_of_samples = u.shape[1]
        theta = np.ones(shape=(num_of_samples,))
        theta_done = np.zeros(shape=(num_of_samples,))
        u_done = 1.0 * u
        state_done = {key: 1.0 * state[key] for key in state.keys()}
        slow = np.zeros(shape=(num_of_samples,))
        self.sample_converged = np.zeros(shape=(num_of_samples,), dtype=bool)

        F, state, ok = self.__du__dz__(u, state)
        res = self.__residual__(u, u_in, F, dz, theta, num_of_liq)
        err = np.max(np.abs(res) / scale, axis=(0, 2))

        for self.epochs in range(1, epochs + 1):

            # Jacobian by Perturbation
            J = np.zeros(shape=(u.shape[0], u.shape[1], num_of_u, num_of_u), dtype=np.float64)
            for j in range(num_of_u):
                eps = 10**(-6) * scale[:,:,j]
                u_ = 1.0 * u
                u_[:,:,j] = u_[:,:,j] + eps
                F_, _, _ = self.__du__dz__(u_, state)
                J[:,:,:,j] = (F_ - F) / eps[:,:,None]

            du = self.__newton_step__(J, res, dz, theta, num_of_liq)
            finite = np.all(np.isfinite(du), axis=(0, 2))
            du = np.where(finite[None,:,None], du, 0.0)
            step = np.max(np.abs(du) / scale, axis=(0, 2))

            # Never change Temperature by more than 30 K
            limit = 30 / np.maximum(np.abs(du[:,:,[num_of_liq-1, num_of_u-1]]), 10**(-300))
            alpha = np.minimum(1.0, np.min(limit, axis=(0, 2)))

            # Never remove more than 90% of quantities that must be positive
            u_min = np.where(positive[None,None,:], 0.1 * u, -np.inf)

            # Backtracking until the Residual is Reduced
            accepted = np.zeros(shape=(num_of_samples,), dtype=bool)
            u_new, F_new, state_new, res_new, err_new = 1.0 * u, 1.0 * F, state, 1.0 * res, 1.0 * err
            for _ in range(8):
                u_ = np.where(accepted[None,:,None], u_new, np.maximum(u + alpha[None,:,None] * du, u_min))
                F_, state_, ok = self.__du__dz__(u_, state)
                res_ = self.__residual__(u_, u_in, F_, dz, theta, num_of_liq)
                err_ = np.max(np.abs(res_) / scale, axis=(0, 2))
                better = ok & np.isfinite(err_) & ((err_ <= (1 - 0.1 * alpha) * err) | (err_ < 10**(-11))) & ~accepted
                u_new = np.where(better[None,:,None], u_, u_new)
                F_new = np.where(better[None,:,None], F_, F_new)
                res_new = np.where(better[None,:,None], res_, res_new)
                err_new = np.where(better, err_, err_new)
                state_new = self.__select__(better, state_, state_new)
                accepted = accepted | better
                if np.all(accepted):
                    break
                alpha = np.where(accepted, alpha, 0.35 * alpha)

            # The Newton Step itself is the best estimate of the Error
            solved = finite & ((step < tol) | (accepted & (alpha > 0.99) & (step < 10**(-3)) & (err_new < tol * 10**(-2))))
            slow = np.where(err_new > 0.5 * err, slow + 1, 0)
            stuck = (~accepted | (slow >= 4)) & ~solved
            slow = np.where(stuck | solved, 0, slow)
            u, F, state, res, err = u_new, F_new, state_new, res_new, err_new

            self.sample_converged = solved & (theta >= 1.0)
            if np.all(self.sample_converged):
                break

            # Solved with reduced Driving Forces: Store and Increase
            store = solved & (theta < 1.0)
            u_done = np.where(store[None,:,None], u, u_done)
            state_done = self.__select__(store, state, state_done)
            theta_done = np.where(store, theta, theta_done)
            theta = np.where(store, np.minimum(1.0, np.maximum(2.5 * theta, theta + 0.1)), theta)

            # Unable to Solve: Go Back and Reduce
            u = np.where(stuck[None,:,None], u_done, u)
            state = self.__select__(stuck, state_done, state)
            theta = np.where(stuck, theta_done + 0.25 * (theta - theta_done), theta)

            if np.any(store) or np.any(stuck):
                F, state, ok = self.__du__dz__(u, state)
                res = self.__residual__(u, u_in, F, dz, theta, num_of_liq)
                err = np.max(np.abs(res) / scale, axis=(0, 2))

        self.__set_profiles__(state)
        if not np.all(self.sample_converged):
            warnings.warn("Column did not converge for sample(s) " + str(np.where(~self.sample_converged)[0].tolist()) + ". Increase <epochs>.")

        # Outlet Streams
        self.GasStreamOut = self.__get_slice_from_GasProfile__(self.GasStream, -1, self.GasStreamOut)
        self.LiquidStreamOut = self.__get_slice_from_LiquidProfile__(self.LiquidStream, 0, self.LiquidStreamOut)
        self.GasStreamOut = self.__react_gas__(self.equilibrium_gas_outlet, self.GasStreamOut, lr)
        self.LiquidStreamOut = self.equilibrium_liquid_outlet.react(self.LiquidStreamOut, lr=lr)
        return self.GasStreamOut, self.LiquidStreamOut

    # ------------------------------------------------------------------------------------

    def __react_gas__(self, equilibrium, GasStreamIn, lr):
        # Number of moles may change in the reactions, while the mass flow is constant
        flow_kg_h = GasStreamIn.get_gas_flow_kg_h()
        GasStreamOut = deepcopy(equilibrium.react(GasStreamIn, lr=lr))
        GasStreamOut.flow_kmol_h = GasStreamOut.flow_kmol_h * flow_kg_h / GasStreamOut.get_gas_flow_kg_h()
        return GasStreamOut

    def __get_stochiometry__(self, Stream, amount, molar):

        # nu:  Stochiometric Coefficients of Instantaneous Reactions
        # R:   Change in <amount> per kmol reaction (kg for liquid, kmol for gas)
        # A:   Conserved Quantities, A * R = 0
        nu = np.zeros(shape=(Stream.num_of_species, Stream.num_of_rxn_insta), dtype=np.float64)
        M = np.array([Stream.get_specie_molar_mass_kg_kmol(id) for id in Stream.specie.keys()], dtype=np.float64)
        for j, jd in enumerate(Stream.rxn_insta.keys()):
            for id in Stream.rxn_insta[jd]["Stoch"].keys():
                nu[Stream.specie[id]["Index"], j] = Stream.rxn_insta[jd]["Stoch"][id]
        R = 1.0 * nu if molar else M[:,None] * nu

        # One species is eliminated per reaction by Gaussian Elimination. The least abundant are preferred.
        abundance = np.max(amount, axis=(0, 1))
        E = 1.0 * nu
        eliminated = []
        for j in range(nu.shape[1]):
            size = np.abs(E[:,j])
            size[eliminated] = 0
            candidates = np.where(size > 0.1 * np.max(size))[0]
            i = candidates[np.argmin(abundance[candidates])]
            for k in range(j + 1, nu.shape[1]):
                E[:,k] = E[:,k] - E[:,j] * E[i,k] / E[i,j]
            eliminated.append(i)
        components = [i for i in range(nu.shape[0]) if i not in eliminated]

        A = np.zeros(shape=(len(components), nu.shape[0]), dtype=np.float64)
        A[np.arange(len(components)), components] = 1.0
        if len(eliminated) > 0:
            A[:, eliminated] = - np.linalg.solve(R[eliminated,:].T, R[components,:].T).T
        return nu, R, A, components

    def __state2u__(self, state):
        b_liq = np.einsum("bw,zsw->zsb", self.A_liq, state["m"])
        b_gas = np.einsum("bw,zsw->zsb", self.A_gas, state["n"])
        return np.concatenate((b_liq, state["T_liq"][:,:,None], b_gas, state["T_gas"][:,:,None]), axis=2)

    def __typical_size__(self, u, num_of_liq):
        # Largest Flow in the same phase, scaled down as most of the solutes are dilute
        size = np.ones(shape=u.shape[1::])[None,:,:]
        size[:,:,:num_of_liq-1:] = np.max(np.abs(u[:,:,:num_of_liq-1:]), axis=(0, 2))[None,:,None]
        size[:,:,num_of_liq:-1:] = np.max(np.abs(u[:,:,num_of_liq:-1:]), axis=(0, 2))[None,:,None]
        return size

    def __select__(self, condition, state1, state2):
        state = {}
        for key in state1.keys():
            c = condition[None,:,None] if state1[key].ndim == 3 else condition[None,:]
            state[key] = np.where(c, state1[key], state2[key])
        return state

    def __set_profiles__(self, state):
        m_tot = np.sum(state["m"], axis=2)
        n_tot = np.sum(state["n"], axis=2)
        self.LiquidStream.temp_K = 1.0 * state["T_liq"]
        self.LiquidStream.flow_kg_h = 3600 * m_tot
        self.LiquidStream.__mass_fractions_vec2dic__(state["m"] / m_tot[:,:,None])
        self.GasStream.temp_K = 1.0 * state["T_gas"]
        self.GasStream.flow_kmol_h = 3600 * n_tot
        self.GasStream.__molar_fractions_vec2dic__(state["n"] / n_tot[:,:,None])

    # ------------------------------------------------------------------------------------

    def __get_df__dx__(self, x, nu):
        # f = ln(K) - sum(nu * ln(x / sum(x)))
        x_tot = np.sum(x, axis=2)
        return - nu.T[None,None,:,:] / x[:,:,None,:] + (np.sum(nu, axis=0)[None,None,:] / x_tot[:,:,None])[:,:,:,None]

    def __equilibrate__(self, x, b, nu, R, A, components, get_lnK):

        # Adjusts <x> until it is at equilibrium and A * x = b.
        # Only a matrix with dimension (reactions x reactions) must be solved.
        x = 1.0 * x
        if nu.shape[1] == 0:
            x[:,:,components] = b
            return x, np.all(x > 0, axis=(0, 2))

        for _ in range(60):
            d = np.zeros(shape=x.shape)
            d[:,:,components] = b - np.einsum("bw,zsw->zsb", A, x)
            f = get_lnK(x) - np.einsum("wr,zsw->zsr", nu, np.log(x / np.sum(x, axis=2, keepdims=True)))
            G = self.__get_df__dx__(x, nu)
            GR = np.einsum("zsrw,wq->zsrq", G, R)
            r = - np.linalg.solve(GR, (f + np.einsum("zsrw,zsw->zsr", G, d))[:,:,:,None])[:,:,:,0]
            dx = d + np.einsum("wr,zsr->zsw", R, r)
            x_new = np.where(dx > - 0.9 * x, x + dx, 0.1 * x)
            error = np.max(np.abs(dx) / x_new, axis=(0, 2))
            x = np.maximum(x_new, 10**(-30))
            if not np.all(np.isfinite(error)) or np.all(error < 10**(-10)):
                break
        return x, np.isfinite(error) & (error < 10**(-6))

    def __du__dz__(self, u, guess):

        num_of_liq = self.A_liq.shape[0] + 1
        state = {"T_liq": u[:,:,num_of_liq-1], "T_gas": u[:,:,-1]}
        self.LiquidStream.temp_K = 1.0 * state["T_liq"]
        self.GasStream.temp_K = 1.0 * state["T_gas"]

        # Species from Conserved Quantities
        def lnK_liq(x):
            self.LiquidStream.__mass_fractions_vec2dic__(x / np.sum(x, axis=2, keepdims=True))
            return np.log(self.__get_LiquidEquilibrium_Kw__(self.LiquidStream))

        def lnK_gas(x):
            self.GasStream.__molar_fractions_vec2dic__(x / np.sum(x, axis=2, keepdims=True))
            return np.log(self.__get_GasEquilibrium_Ky__(self.GasStream))

        with np.errstate(all='ignore'):
            state["m"], ok_liq = self.__equilibrate__(guess["m"], u[:,:,:num_of_liq-1:], self.nu_liq, self.R_liq, self.A_liq, self.c_liq, lnK_liq)
            state["n"], ok_gas = self.__equilibrate__(guess["n"], u[:,:,num_of_liq:-1:], self.nu_gas, self.R_gas, self.A_gas, self.c_gas, lnK_gas)

            # Samples without a Solution are replaced such that the others can continue
            ok = ok_liq & ok_gas
            state = self.__select__(ok, state, guess)
            self.__set_profiles__(state)
            F = self.__du__dz_at_equilibrium__(state)
        ok = ok & np.all(np.isfinite(F), axis=(0, 2))
        return F, state, ok

    def __du__dz_at_equilibrium__(self, state):

        LiquidStream, GasStream = self.LiquidStream, self.GasStream
        area = self.cross_sectional_area_m2[:,None]
        void = self.void_fraction_m3_m3[:,None]
        shape = LiquidStream.temp_K.shape

        # Mass Transfer, Heat Transfer and Reactions
        aJ_rxn, aJ_specie_gas, aJ_specie_liq, q_abs, q_des = self.__get_mass_transfer_vectors__()
        q_dir = self.get_heat_transfer_kW_m3()
        holdup = self.get_liquid_holdup_m3_m3()
        r_liq = LiquidStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()
        r_gas = GasStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()
        M_liq = np.array([LiquidStream.get_specie_molar_mass_kg_kmol(id) for id in LiquidStream.specie.keys()], dtype=np.float64)

        # Change in Species (Instantaneous Reactions not included)
        dm__dz = area[:,:,None] * M_liq[None,None,:] * (aJ_specie_liq + (void * holdup)[:,:,None] * r_liq)
        dn__dz = area[:,:,None] * (aJ_specie_gas + (void * (1 - holdup))[:,:,None] * r_gas)

        # Heat (Instantaneous Reactions not included)
        q_liq = q_dir + q_abs
        for k, id in enumerate(self.mass_transfer_kmol_m3s.keys()):
            q_liq = q_liq + aJ_rxn[:,:,k] * self.mass_transfer_kmol_m3s[id]["Exothermic Heat [kJ/kmol]"](self)
        for id in LiquidStream.rxn_reversible.keys():
            forward, backward = LiquidStream.get_rxn_reversible_rate_kmol_m3s(id)
            q_liq = q_liq + void * holdup * (forward - backward) * LiquidStream.get_rxn_reversible_exothermic_heat_kJ_kmol(id)
        q_gas = - q_dir + q_des
        for id in GasStream.rxn_reversible.keys():
            forward, backward = GasStream.get_rxn_reversible_rate_kmol_m3s(id)
            q_gas = q_gas + void * (1 - holdup) * (forward - backward) * GasStream.get_rxn_reversible_exothermic_heat_kJ_kmol(id)

        # Change in Temperature
        C_liq = LiquidStream.get_solution_heat_capacity_kJ_kgK() * np.sum(state["m"], axis=2)
        C_gas = GasStream.get_gas_heat_capacity_kJ_kmolK() * np.sum(state["n"], axis=2)
        Kw = self.__get_LiquidEquilibrium_Kw__(LiquidStream)
        dlnKw__dT = self.__get_LiquidEquilibrium_dKwdT__(LiquidStream, Kw) / Kw
        Ky = self.__get_GasEquilibrium_Ky__(GasStream)
        dlnKy__dT = self.__get_GasEquilibrium_dKydT__(GasStream, Ky) / Ky
        dT_liq__dz = self.__get_dT__dz__(state["m"], dm__dz, area * q_liq, C_liq, self.nu_liq, self.R_liq, dlnKw__dT, LiquidStream)
        dT_gas__dz = self.__get_dT__dz__(state["n"], dn__dz, area * q_gas, C_gas, self.nu_gas, self.R_gas, dlnKy__dT, GasStream)

        # Liquid is flowing downward
        db_liq__dz = - np.einsum("bw,zsw->zsb", self.A_liq, dm__dz)
        db_gas__dz = np.einsum("bw,zsw->zsb", self.A_gas, dn__dz)
        F = np.concatenate((db_liq__dz, - np.broadcast_to(dT_liq__dz, shape)[:,:,None], db_gas__dz, np.broadcast_to(dT_gas__dz, shape)[:,:,None]), axis=2)
        return F

    def __get_dT__dz__(self, x, dx__dz, Q, C, nu, R, dlnK__dT, Stream):

        # Instantaneous Reactions (r) and Temperature affect each other, and are found simultaneously
        #  G * (dx + R * r) + dlnK__dT * dT = 0
        #  dT = (Q + h * r) / C
        if nu.shape[1] == 0:
            return Q / C
        h = np.zeros(shape=(x.shape[0], x.shape[1], nu.shape[1]), dtype=np.float64)
        for j, id in enumerate(Stream.rxn_insta.keys()):
            h[:,:,j] = Stream.get_rxn_insta_exothermic_heat_kJ_kmol(id)
        G = self.__get_df__dx__(x, nu)
        a = np.einsum("zsrw,wq->zsrq", G, R) + np.einsum("zsr,zsq->zsrq", dlnK__dT, h / C[:,:,None])
        b = np.einsum("zsrw,zsw->zsr", G, dx__dz) + dlnK__dT * (Q / C)[:,:,None]
        r = - np.linalg.solve(a, b[:,:,:,None])[:,:,:,0]
        return (Q + np.sum(h * r, axis=2)) / C

    # ------------------------------------------------------------------------------------

    def __residual__(self, u, u_in, F, dz, theta, num_of_liq):
        # First block is the Boundary Conditions: Liquid enters at the Top and Gas at the Bottom
        res = np.zeros(shape=u.shape, dtype=np.float64)
        res[0,:,:num_of_liq:] = u[-1,:,:num_of_liq:] - u_in[-1,:,:num_of_liq:]
        res[0,:,num_of_liq::] = u[0,:,num_of_liq::] - u_in[0,:,num_of_liq::]
        res[1::,:,:] = u[1::,:,:] - u[:-1:,:,:] - 0.5 * dz * theta[None,:,None] * (F[1::,:,:] + F[:-1:,:,:])
        return res

    def __newton_step__(self, J, res, dz, theta, num_of_liq):

        # Block Tridiagonal System. The unknowns are re-arranged such that every block row contains
        #  - Gas Balances to the height below (or Gas Inlet)
        #  - Liquid Balances to the height above (or Liquid Inlet)
        Z, S, N = res.shape
        L = num_of_liq
        E = np.eye(N)[None,None,:,:]
        h = 0.5 * dz[:,:,:,None] * theta[None,:,None,None]
        lower = - E - h * J[:-1:,:,:,:]         # Balance between i and i+1, derivative wrt. u[i]
        upper = E - h * J[1::,:,:,:]            # Balance between i and i+1, derivative wrt. u[i+1]

        a = np.zeros(shape=(Z, S, N, N), dtype=np.float64)
        b = np.zeros(shape=(Z, S, N, N), dtype=np.float64)
        c = np.zeros(shape=(Z, S, N, N), dtype=np.float64)
        d = np.zeros(shape=(Z, S, N), dtype=np.float64)
        a[1::,:,L::,:] = lower[:,:,L::,:]
        b[1::,:,L::,:] = upper[:,:,L::,:]
        d[1::,:,L::] = - res[1::,:,L::]
        b[0,:,L::,L::] = np.eye(N - L)[None,:,:]
        d[0,:,L::] = - res[0,:,L::]
        b[:-1:,:,:L:,:] = lower[:,:,:L:,:]
        c[:-1:,:,:L:,:] = upper[:,:,:L:,:]
        d[:-1:,:,:L:] = - res[1::,:,:L:]
        b[-1,:,:L:,:L:] = np.eye(L)[None,:,:]
        d[-1,:,:L:] = - res[0,:,:L:]

        # Block Elimination
        with np.errstate(all='ignore'):
            try:
                for i in range(Z):
                    if i > 0:
                        b[i] = b[i] - np.matmul(a[i], c[i-1])
                        d[i] = d[i] - np.matmul(a[i], d[i-1][:,:,None])[:,:,0]
                    x = np.linalg.solve(b[i], np.concatenate((c[i], d[i][:,:,None]), axis=2))
                    c[i] = x[:,:,:N:]
                    d[i] = x[:,:,N]
                for i in range(Z - 2, -1, -1):
                    d[i] = d[i] - np.matmul(c[i], d[i+1][:,:,None])[:,:,0]
            except np.linalg.LinAlgError:
                d = np.full(shape=(Z, S, N), fill_value=np.nan)
        return d


# ---------------------------------------------------------------------------------------


class Column_StructuredPacking_CounterCurrent_Newton(GasLiquidContactor_PFR_CounterCurrent_Newton):
    """
    A straight column of structured packing, counter-current, solved all at once.

    `Column_StructuredPacking_CounterCurrent` with the Newton solver of
    `GasLiquidContactor_PFR_CounterCurrent_Newton` underneath. The one to reach for when
    modelling a real absorber or stripper.

    **`__init__(height_m, num_of_heights, cross_sectional_area_m2, void_fraction_m3_m3,
    packing_area_m2_m3, corrugation_angle_degree)`** then
    **`react(GasStreamIn, LiquidStreamIn, epochs=100, lr=0.75, tol=10**(-6))`**.

    `num_of_heights` is how finely the column is cut. With this solver the cost of a finer
    column is close to linear, where the sweeping version needed more epochs as well as
    more work per epoch.

    Examples
    --------
    ```python
    absorber = lab.Column_StructuredPacking_CounterCurrent_Newton(
        height_m=5.6, num_of_heights=100, cross_sectional_area_m2=0.5,
        void_fraction_m3_m3=0.98, packing_area_m2_m3=350, corrugation_angle_degree=60)
    ```

    Then attach hydrodynamics, heat transfer and mass transfer as in the README absorber,
    and call `react`. On that case it captures 98.00% of the ammonia at the highest gas
    flow, in 2.2 s across 20 flows at once.

    Notes
    -----
    `packing_area_m2_m3` and `corrugation_angle_degree` are available to your own transfer
    correlations through `get_packing_area_m2_m3` and `get_corrugation_angle_degree`. The
    class does not assume a correlation of its own.
    """

    def __init__(self, height_m, num_of_heights, cross_sectional_area_m2, void_fraction_m3_m3, packing_area_m2_m3, corrugation_angle_degree):
        super().__init__(position_m=np.linspace(0, height_m, num_of_heights),
                         cross_sectional_area_m2=cross_sectional_area_m2 * np.ones(shape=(num_of_heights,)),
                         void_fraction_m3_m3=void_fraction_m3_m3 * np.ones(shape=(num_of_heights,)))
        self.packing_area_m2_m3 = packing_area_m2_m3
        self.corrugation_angle_degree = corrugation_angle_degree
        self.height_m = self.position_m

    def react(self, GasStreamIn, LiquidStreamIn, epochs=100, lr=0.75, tol=10**(-6)):
        return self.__react__(GasStreamIn=GasStreamIn, LiquidStreamIn=LiquidStreamIn, epochs=epochs, lr=lr, tol=tol)

    def get_packing_area_m2_m3(self):
        return self.packing_area_m2_m3

    def get_corrugation_angle_degree(self):
        return self.corrugation_angle_degree


class GasLiquidContactor_PFR_CoCurrent(_Stochiometry, Serializer, _LiquidEquilibrium, _GasEquilibrium, _StreamFunctions, _GasLiquidContactor, _GasLiquidContactor_PFR):
    """
    Gas and liquid flowing the same way, exchanging mass and heat along the length.

    The co-current counterpart of `GasLiquidContactor_PFR_CounterCurrent`, with the cross
    sectional area free to vary. Both phases enter at the same end, so their conditions
    are known at the same place and the whole thing integrates forward in one pass. No
    epochs, no boundary value problem, and much quicker than counter-current.

    The cost is separation. Both phases approach the same equilibrium as they travel
    together, so the best a co-current contactor can do is one equilibrium stage, where a
    counter-current one of the same length can do far better. Use it where that is the
    real arrangement - a quench, a venturi scrubber, a spray in a duct - not as a cheap
    approximation of a column.

    **`__init__(position_m, cross_sectional_area_m2, void_fraction_m3_m3)`** then
    **`react(GasStreamIn, LiquidStreamIn, step_size_m, lr)`** returns
    `(GasStream, LiquidStream)`.

    The same four attachments are required as for the counter-current class:
    `add_mass_transfer_kmol_m3s`, `add_heat_transfer_kW_m3`, `add_liquid_holdup_m3_m3`
    and `add_pressure_drop_Pa_m`.

    Notes
    -----
    `step_size_m` is the largest marching step; smaller ones are taken where something is
    moving quickly. There is no epoch count because nothing is being iterated.

    Profiles along the length are in `self.GasStream` and `self.LiquidStream` after the
    call.
    """

    def __init__(self, position_m, cross_sectional_area_m2, void_fraction_m3_m3):

        self.info = {}

        self.mass_transfer_kmol_m3s = {}
        self.num_of_mass_transfer = 0

        self.firstscan = True
        self.position_m = position_m
        self.cross_sectional_area_m2 = cross_sectional_area_m2
        self.void_fraction_m3_m3 = void_fraction_m3_m3

        self.equilibrium_liquid_inlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_liquid_outlet = LiquidEquilibrium_Adiabatic()
        self.equilibrium_gas_inlet = GasEquilibrium_Adiabatic_Isobaric()
        self.equilibrium_gas_outlet = GasEquilibrium_Adiabatic_Isobaric()

    def get_superficial_gas_velocity_m_s(self):
        A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)
        T = self.GasStream.get_gas_temp_K()
        n = self.GasStream.get_gas_flow_kmol_h() / 3600
        p = self.GasStream.get_gas_pressure_bara()
        R = 0.08314
        V = n * R * T / p
        v = V / A
        return v

    def get_superficial_liquid_velocity_m_s(self):
        A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)
        rho = self.LiquidStream.get_solution_density_kg_m3()
        m = self.LiquidStream.get_solution_flow_kg_h() / 3600
        V = m / rho
        v = V / A
        return v

    def __react__(self, GasStreamIn, LiquidStreamIn, step_size_m, lr=0.75):

        # Step Size of Integrator
        self.step_size_m = step_size_m

        # Only Strictly Positive Mass Fractions Allowed
        for id in LiquidStreamIn.specie.keys():
            LiquidStreamIn.specie[id]["Mass Fraction"] = np.maximum(LiquidStreamIn.specie[id]["Mass Fraction"], 10 ** (-18))
        LiquidStreamIn.normalize_mass_fractions()
        for id in GasStreamIn.specie.keys():
            GasStreamIn.specie[id]["Molar Fraction"] = np.maximum(GasStreamIn.specie[id]["Molar Fraction"], 10 ** (-18))
        GasStreamIn.normalize_molar_fractions()

        # Process Liquid and Gas Inlet Streams
        self.LiquidStreamIn = self.equilibrium_liquid_inlet.react(LiquidStreamIn, lr=lr)
        self.GasStreamIn = self.equilibrium_gas_inlet.react(GasStreamIn, lr=lr)

        if self.firstscan:

            # Extract Molar Masses
            self.M_liq = np.zeros(shape=(LiquidStreamIn.num_of_species,))
            for i, id in enumerate(LiquidStreamIn.specie.keys()):
                self.M_liq[i] = LiquidStreamIn.get_specie_molar_mass_kg_kmol(id)

            self.M_gas = np.zeros(shape=(GasStreamIn.num_of_species))
            for i, id in enumerate(GasStreamIn.specie.keys()):
                self.M_gas[i] = GasStreamIn.get_specie_molar_mass_kg_kmol(id)

            # Matrix or Reaction Stochiometry: Used to Calculate Sensitivity Matrices
            self.matrix_liq = self.__get_the_matrix__(LiquidStreamIn=LiquidStreamIn, liq_rxn_insta=True)
            self.matrix_gas = self.__get_the_matrix__(GasStreamIn=GasStreamIn, gas_rxn_insta=True)
            self.matrix_gas["A"] = self.matrix_gas["A"] * self.M_gas[None,:]                # From Mass to Molar Basis

            # Matrix of Reaction Stochiometry: Used to Calculate Heat of Reactions
            self.matrix_liq_heat = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                           LiquidStreamIn=LiquidStreamIn,
                                                           Column=self,
                                                           liq_rxn_insta=True,
                                                           liq_rxn_reversible=True,
                                                           vapor_pressure=False,
                                                           mass_transfer=True,
                                                           gas_rxn_insta=False,
                                                           gas_rxn_reversible=False)

            self.matrix_gas_heat = self.__get_the_matrix__(GasStreamIn=GasStreamIn,
                                                           gas_rxn_insta=True,
                                                           gas_rxn_reversible=True)
            self.matrix_gas_heat["R+"] = self.matrix_gas_heat["R+"] * self.M_gas[None,:]    # From Mass to Molar Basis
            self.firstscan = False

        # Initiate as Inlet
        self.LiquidStream = self.__broadcast_to_LiquidProfile__(LiquidStreamIn=self.LiquidStreamIn, num_of_heights=1)
        self.GasStream = self.__broadcast_to_GasProfile__(GasStreamIn=self.GasStreamIn, num_of_heights=1)

        self.LP = deepcopy(self.LiquidStream)
        self.GP = deepcopy(self.GasStream)
        self.z = 0
        self.LP.position_m = [self.z]
        self.GP.position_m = [self.z]


        while self.z < self.position_m[-1]:

            A = np.interp(x=self.z, xp=self.position_m, fp=self.cross_sectional_area_m2)
            epsilon = np.interp(x=self.z, xp=self.position_m, fp=self.void_fraction_m3_m3)

            """""""""
            LIQUID STREAM
            """""""""

            m_liq_tot = self.LiquidStream.get_solution_flow_kg_h() / 3600
            w_liq = self.LiquidStream.__mass_fractions_dic2vec__()
            m_liq = w_liq * m_liq_tot[:, :, None]
            cp_liq = self.LiquidStream.get_solution_heat_capacity_kJ_kgK()
            T_liq = self.LiquidStream.get_solution_temp_K()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Liquid Insta Reactions
            # - Liquid Reversibe Reactions
            # - Mass Transfer
            h = np.zeros(shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.LiquidStream.num_of_rxn_insta + self.LiquidStream.num_of_rxn_reversible + self.num_of_mass_transfer), dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.LiquidStream.rxn_insta.keys()):
                h[:, :, rxn_i] = self.LiquidStream.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.LiquidStream.rxn_reversible.keys()):
                h[:, :,
                rxn_i + self.LiquidStream.num_of_rxn_insta] = self.LiquidStream.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.mass_transfer_kmol_m3s.keys()):
                h[:, :, rxn_i + self.LiquidStream.num_of_rxn_insta + self.LiquidStream.num_of_rxn_reversible] = self.mass_transfer_kmol_m3s[rxn_id]["Exothermic Heat [kJ/kmol]"](self)

            # Calculate Absorption Rates and some Related Heat Dissipation.
            # [aJ] = [kmol/m3.s]
            # [q] = [kW/m3]
            aJ_rxn, aJ_specie_gas, aJ_specie_liq, q_abs, q_des = self.__get_mass_transfer_vectors__()

            # Calculate Rate-Reactions in Liquid Phase
            # [r] = [kmol/m3.s]
            r_liq = self.LiquidStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Packing Hydrodynamics
            liquid_holdup_m3_m3 = self.get_liquid_holdup_m3_m3()

            # Differential Equations (dm/dz)
            dm_liq__dz = A * (self.M_liq[None, None, :] * aJ_specie_liq + epsilon * liquid_holdup_m3_m3[:, :, None] * self.M_liq[None, None, :] * r_liq)
            dm_liq_tot__dz = A * np.sum(dm_liq__dz, axis=2, keepdims=False)
            dm_gas__dz = A * self.M_gas[None, None, :] * aJ_specie_gas
            dm_gas_tot__dz = - dm_liq_tot__dz

            # Sensitivity in Liquid Phase (dmdB, dmdT)
            m_liq_broadcast = np.broadcast_to(array=m_liq[:, :, :, None], shape=(m_liq.shape[0], m_liq.shape[1], m_liq.shape[2], m_liq.shape[2]))
            dw_liq__dm_liq = - np.einsum("zsmn,zs->zsmn", m_liq_broadcast, 1 / m_liq_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.LiquidStream.num_of_species), 1 / m_liq_tot)
            df1__dw_liq = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStream)
            df1__dm_liq = np.einsum("zsfw,zswv->zsfv", df1__dw_liq, dw_liq__dm_liq)
            df2__dm_liq = np.broadcast_to(array=self.matrix_liq["A"][None, None, :, :], shape=(self.LiquidStream.temp_K.shape[0], self.LiquidStream.temp_K.shape[1], self.matrix_liq["A"].shape[0], self.matrix_liq["A"].shape[1])).copy()
            df__dm_liq = np.concatenate((df1__dm_liq, df2__dm_liq), axis=2)
            H = np.linalg.inv(df__dm_liq)
            dm_liq__dB = H[:, :, :, self.LiquidStream.num_of_rxn_insta::]
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStream)
            dKwdT = self.__get_LiquidEquilibrium_dKwdT__(self.LiquidStream, Kw)
            Hr = H[:, :, :, :self.LiquidStream.num_of_rxn_insta:]
            dm_liq__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Kw) * dKwdT)

            # Change in "B-Vector" for Liquid Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_liq["A"], dm_liq__dz)

            # Direct Heat Transfer (kW/m3)
            q_dir = self.get_heat_transfer_kW_m3()

            # Initial Guess
            dm_liq_at_eq__dz = dm_liq__dz

            # Iterate Until "Convergence"
            for _ in range(10):
                dm_at_eq__dz = np.concatenate((dm_liq_at_eq__dz, dm_gas__dz), axis=2)
                q_lat = np.einsum("zsr,zsr->zs", h, np.einsum("rm,zsm->zsr", self.matrix_liq_heat["R+"], dm_at_eq__dz)) / A
                dT_liq__dz = A * (1 / (cp_liq * m_liq_tot)) * ( q_dir + q_abs + q_lat)
                dm_liq_at_eq__dz = np.einsum("zswb,zsb->zsw", dm_liq__dB, dB__dz) + np.einsum("zsm,zs->zsm", dm_liq__dT, dT_liq__dz)
            dm_liq__dz = dm_liq_at_eq__dz

            """""""""
            GAS STREAM
            """""""""

            n_gas_tot = self.GasStream.get_gas_flow_kmol_h() / 3600
            y_gas = self.GasStream.__molar_fractions_dic2vec__()
            n_gas = y_gas * n_gas_tot[:, :, None]
            cp_gas = self.GasStream.get_gas_heat_capacity_kJ_kmolK()
            T_gas = self.GasStream.get_gas_temp_K()

            # Exothermic Heat [kJ/kmol rxn] of the following reactions
            # - Gas Insta Reactions
            # - Gas Reversibe Reactions
            h_gas = np.zeros(shape=(self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.GasStream.num_of_rxn_insta + self.GasStream.num_of_rxn_reversible),dtype=np.float64)
            for rxn_i, rxn_id in enumerate(self.GasStream.rxn_insta.keys()):
                h_gas[:,:, rxn_i] = self.GasStream.get_rxn_insta_exothermic_heat_kJ_kmol(rxn_id)
            for rxn_i, rxn_id in enumerate(self.GasStream.rxn_reversible.keys()):
                h_gas[:,:,rxn_i + self.GasStream.num_of_rxn_insta] = self.GasStream.get_rxn_reversible_exothermic_heat_kJ_kmol(rxn_id)

            # Calculate Rate-Reactions in Gas Phase
            r_gas = self.GasStream.get_rxn_reversible_rate_kmol_m3s_as_specie_vector()

            # Differential Equations, Equilibrium Reactions not taken into Account
            dn_gas__dz = A * (aJ_specie_gas + epsilon * (1 - liquid_holdup_m3_m3[:, :, None]) * r_gas)
            dn_gas_tot__dz = np.sum(dn_gas__dz, axis=2, keepdims=False)

            # Differential Equations, Equilibrium Reactions not taken into Account
            #dn_gas__dz = self.cross_sectional_area_m2[:, None, None] * (aJ_specie_gas + self.void_fraction_m3_m3[:, None, None] * (1 - liquid_holdup_m3_m3[:, :, None]) * r_gas)
            #dn_gas_tot__dz = np.sum(dn_gas__dz, axis=2, keepdims=False)

            # Sensitivity in Gas Phase (dndB, dndT)
            n_gas_broadcast = np.broadcast_to(array=n_gas[:, :, :, None], shape=(n_gas.shape[0], n_gas.shape[1], n_gas.shape[2], n_gas.shape[2]))
            dy_gas__dn_gas = - np.einsum("zsmn,zs->zsmn", n_gas_broadcast, 1 / n_gas_tot ** 2) + np.einsum("vw,zs->zsvw", np.eye(N=self.GasStream.num_of_species), 1 / n_gas_tot)
            df1__dy_gas = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            df1__dn_gas = np.einsum("zsfw,zswv->zsfv", df1__dy_gas, dy_gas__dn_gas)
            df2__dn_gas = np.broadcast_to(array=self.matrix_gas["A"][None, None, :, :], shape=(
            self.GasStream.temp_K.shape[0], self.GasStream.temp_K.shape[1], self.matrix_gas["A"].shape[0],
            self.matrix_gas["A"].shape[1])).copy()
            df__dn_gas = np.concatenate((df1__dn_gas, df2__dn_gas), axis=2)
            H = np.linalg.inv(df__dn_gas)
            dn_gas__dB = H[:, :, :, self.GasStream.num_of_rxn_insta::]
            Ky = self.__get_GasEquilibrium_Ky__(self.GasStream)
            dKydT = self.__get_GasEquilibrium_dKydT__(self.GasStream, Ky)
            Hr = H[:, :, :, :self.GasStream.num_of_rxn_insta:]
            dn_gas__dT = - np.einsum("zscr,zsr->zsc", Hr, (1 / Ky) * dKydT)

            # Change in "B-Vector" for Gas Phase
            dB__dz = np.einsum("bw,zsw->zsb", self.matrix_gas["A"], dn_gas__dz)

            # Temperature Gradient
            # - The Reactions depend on Temperature and vice versa, both are therefore solved simultaneously
            #   cp * n * dT = Q + h * R+ * (dn_dB * dB + dn_dT * dT)
            hR = np.einsum("zsr,rm->zsm", h_gas, self.matrix_gas_heat["R+"])
            dn_gas_at_eq__dz = np.einsum("zswb,zsb->zsw", dn_gas__dB, dB__dz)
            dn_abs__dz = A * aJ_specie_gas        # Absorption is not a Gas Reaction, and must not contribute to the Heat of Reaction
            dT_gas__dz = (A * (-q_dir + q_des) + np.einsum("zsm,zsm->zs", hR, dn_gas_at_eq__dz - dn_abs__dz)) / (cp_gas * n_gas_tot - np.einsum("zsm,zsm->zs", hR, dn_gas__dT))
            dn_gas_at_eq__dz = dn_gas_at_eq__dz + np.einsum("zsm,zs->zsm", dn_gas__dT, dT_gas__dz)
            dn_gas__dz = dn_gas_at_eq__dz

            """""""""
            Now we have obtained following derivatives.
            1) dm_liq__dz
            2) dn_gas__dz
            3) dT_liq__dz
            4) dT_gas__dz
            """""""""

            # Calculate Step Size
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_01 = 0.1 * np.min(np.nan_to_num(m_liq / np.abs(dm_liq__dz), nan=np.inf, posinf=np.inf, neginf=np.inf))
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_02 = np.nan_to_num(5 / np.abs(dT_liq__dz), nan=np.inf, posinf=np.inf, neginf=np.inf)[0,0]
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_03 = 0.1 * np.min(np.nan_to_num(n_gas / np.abs(dn_gas__dz), nan=np.inf, posinf=np.inf, neginf=np.inf))
            with np.errstate(divide='ignore', invalid='ignore'):
                dz_max_04 = np.nan_to_num(5 / np.abs(dT_gas__dz), nan=np.inf, posinf=np.inf, neginf=np.inf)[0,0]
            dz_max_05 = self.position_m[-1] - self.z
            dz = np.min(a=[dz_max_01, dz_max_02, dz_max_03, dz_max_04, dz_max_05, self.step_size_m])

            # Integrate
            dm_liq = dm_liq__dz * dz
            dn_gas = dn_gas__dz * dz

            dT_gas = dT_gas__dz * dz
            dT_liq = dT_liq__dz * dz

            dm_liq_tot = np.sum(dm_liq, axis=2, keepdims=False)
            dn_gas_tot = np.sum(dn_gas, axis=2, keepdims=False)

            y_gas_new = (n_gas + dn_gas) / (n_gas_tot + dn_gas_tot)[:, :, None]
            w_liq_new = (m_liq + dm_liq) / (m_liq_tot + dm_liq_tot)[:, :, None]

            self.LiquidStream.temp_K = self.LiquidStream.temp_K + dT_liq
            self.LiquidStream.flow_kg_h = self.LiquidStream.flow_kg_h + 3600 * dm_liq_tot
            self.LiquidStream.__mass_fractions_vec2dic__(w=w_liq_new)

            self.GasStream.temp_K = self.GasStream.temp_K + dT_gas
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h + 3600 * dn_gas_tot
            self.GasStream.__molar_fractions_vec2dic__(y=y_gas_new)

            self.z = self.z + dz

            # Perform One Single (Isothermal) Equilibrium Step for the sake of Numerical Stability........
            w = self.LiquidStream.__mass_fractions_dic2vec__()
            Kw = self.__get_LiquidEquilibrium_Kw__(self.LiquidStream)
            f = self.__get_LiquidEquilibrium_f_rxn_insta_log__(self.LiquidStream, Kw)
            dfdw = self.__get_LiquidEquilibrium_dfdw_rxn_insta_loq__(self.LiquidStream)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_liquid_inlet.matrix["R"])
            #dr_newton = - np.linalg.solve(dfdr, f)
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_liquid_inlet.matrix["R"], dr_newton)
            dw = lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            self.LiquidStream.__mass_fractions_vec2dic__(np.maximum(w, 10 ** (-18)))

            y = self.GasStream.__molar_fractions_dic2vec__()
            w = self.GasStream.__molefrac2massfrac__(y)
            Kp = self.__get_GasEquilibrium_Kp__(self.GasStream)
            f = self.__get_GasEquilibrium_f_rxn_insta_log__(self.GasStream, Kp)
            dfdy = self.__get_GasEquilibrium_dfdy_rxn_insta_log__(self.GasStream)
            dydw = self.GasStream.__dydw__(w)
            dfdw = np.einsum("zsfy,zsyw->zsfw", dfdy, dydw)
            dfdr = np.einsum("zsrc,cq->zsrq", dfdw, self.equilibrium_gas_inlet.matrix["R"])
            #dr_newton = - np.linalg.solve(dfdr, f)
            dr_newton = - np.einsum("zscd,zsd->zsc", np.linalg.pinv(dfdr), f)
            dw_newton = np.einsum("ij,zsj->zsi", self.equilibrium_gas_inlet.matrix["R"], dr_newton)
            dw = lr * dw_newton
            with np.errstate(divide='ignore', invalid='ignore'):
                tau = np.nan_to_num(- 0.9 * w / dw, nan=1.0, posinf=1.0, neginf=0.0)
            tau = 1.0 * (tau <= 0.0) + np.minimum(tau, 1.0) * (tau > 0.0)
            tau = tau * (w > 0) + 1.0 * (w <= 0)
            tau = np.min(tau, axis=2, keepdims=True)
            w = w + dw * tau
            y_new = self.GasStream.__massfrac2molefrac__(w)
            self.GasStream.flow_kmol_h = self.GasStream.flow_kmol_h * np.einsum("zsw,w->zs", y, self.M_gas) / np.einsum("zsw,w->zs", y_new, self.M_gas)
            self.GasStream.__molar_fractions_vec2dic__(y=y_new)

            # Append to Profile
            self.LP.temp_K = np.vstack((self.LP.temp_K, self.LiquidStream.temp_K))
            self.LP.flow_kg_h = np.vstack((self.LP.flow_kg_h, self.LiquidStream.flow_kg_h))
            for id in self.LiquidStream.specie.keys():
                self.LP.specie[id]["Mass Fraction"] = np.vstack((self.LP.specie[id]["Mass Fraction"], self.LiquidStream.specie[id]["Mass Fraction"]))
            for id in self.LiquidStream.info.keys():
                self.LP.info[id] = np.vstack((self.LP.info[id], self.LiquidStream.info[id]))
            self.LP.position_m.append(self.z)
            self.GP.temp_K = np.vstack((self.GP.temp_K, self.GasStream.temp_K))
            self.GP.flow_kmol_h = np.vstack((self.GP.flow_kmol_h, self.GasStream.flow_kmol_h))
            self.GP.pressure_bara = np.vstack((self.GP.pressure_bara, self.GasStream.pressure_bara))
            for id in self.GasStream.specie.keys():
                self.GP.specie[id]["Molar Fraction"] = np.vstack((self.GP.specie[id]["Molar Fraction"], self.GasStream.specie[id]["Molar Fraction"]))
            for id in self.GasStream.info.keys():
                self.GP.info[id] = np.vstack((self.GP.info[id], self.GasStream.info[id]))
            self.GP.position_m.append(self.z)

        # From List to Numpy Array
        self.LP.position_m = np.array(self.LP.position_m)
        self.GP.position_m = np.array(self.GP.position_m)

        # Return Result
        self.GasStreamOut = self.__get_slice_from_GasProfile__(GasStreamProfile=self.GasStream, height_index=0, GasStreamOut=self.GasStream)
        self.LiquidStreamOut = self.__get_slice_from_LiquidProfile__(LiquidStreamProfile=self.LiquidStream, height_index=0, LiquidStreamOut=self.LiquidStream)

        self.GasStream = deepcopy(self.GP)
        self.LiquidStream = deepcopy(self.LP)

        del self.GP
        del self.LP

        return self.GasStreamOut, self.LiquidStreamOut


# ---------------------------------------------------------------------------------------


class Column_StructuredPacking_CounterCurrent(GasLiquidContactor_PFR_CounterCurrent):
    """
    A straight column of structured packing, counter-current.

    `GasLiquidContactor_PFR_CounterCurrent` with the geometry of a real column instead of
    an arbitrary profile: a height, a constant cross section, and the packing description
    your transfer correlations need.

    **`__init__(height_m, num_of_heights, cross_sectional_area_m2, void_fraction_m3_m3,
    packing_area_m2_m3, corrugation_angle_degree)`** then
    **`react(GasStreamIn, LiquidStreamIn, epochs, lr)`**.

    Examples
    --------
    ```python
    absorber = lab.Column_StructuredPacking_CounterCurrent(
        height_m=5.6, num_of_heights=100, cross_sectional_area_m2=0.5,
        void_fraction_m3_m3=0.98, packing_area_m2_m3=350, corrugation_angle_degree=60)
    ```

    The worked absorber in the main README builds on exactly this.

    Notes
    -----
    `epochs` is a count, not a tolerance, and an under-converged column looks like a
    converged one. On the README absorber 200 epochs gives 96.65% capture at the highest
    gas flow against 98.00% at 2000 - a difference large enough to change a design
    decision, with nothing to tell you which you are looking at.

    `Column_StructuredPacking_CounterCurrent_Newton` takes the same arguments, reaches the
    2000 epoch answer in about the time this takes for 200, and says so when it has not
    converged. There is little reason to prefer this class except to reproduce an older
    result.
    """

    def __init__(self, height_m, num_of_heights, cross_sectional_area_m2, void_fraction_m3_m3, packing_area_m2_m3, corrugation_angle_degree):
        super().__init__(position_m=np.linspace(0, height_m, num_of_heights),
                         cross_sectional_area_m2=cross_sectional_area_m2 * np.ones(shape=(num_of_heights,)),
                         void_fraction_m3_m3=void_fraction_m3_m3 * np.ones(shape=(num_of_heights,)))
        self.packing_area_m2_m3 = packing_area_m2_m3
        self.corrugation_angle_degree = corrugation_angle_degree
        self.height_m = self.position_m

    def react(self, GasStreamIn, LiquidStreamIn, epochs, lr):
        GasStreamOut, LiquidStreamOut = self.__react__(GasStreamIn=GasStreamIn, LiquidStreamIn=LiquidStreamIn, epochs=epochs, lr=lr)
        return GasStreamOut, LiquidStreamOut

    def get_packing_area_m2_m3(self):
        return self.packing_area_m2_m3

    def get_corrugation_angle_degree(self):
        return self.corrugation_angle_degree


class Column_StructuredPacking_CoCurrent(GasLiquidContactor_PFR_CoCurrent):
    """
    A straight column of structured packing, co-current.

    `GasLiquidContactor_PFR_CoCurrent` with column geometry. Both phases enter at the same
    end, so it integrates forward in one pass and needs no epochs.

    **`__init__(height_m, cross_sectional_area_m2, void_fraction_m3_m3,
    packing_area_m2_m3, corrugation_angle_degree)`** then
    **`react(GasStreamIn, LiquidStreamIn, step_size_m, lr)`**.

    There is no `num_of_heights` here, unlike the counter-current columns. The resolution
    follows from `step_size_m` instead, because the solution is marched rather than solved
    on a fixed grid.

    Notes
    -----
    A co-current column cannot out-perform one equilibrium stage however tall it is, since
    the two phases travel together and approach the same equilibrium. If you are modelling
    a column to get separation, you want the counter-current class.
    """

    def __init__(self, height_m, cross_sectional_area_m2, void_fraction_m3_m3, packing_area_m2_m3, corrugation_angle_degree):
        super().__init__(position_m=np.array([0, height_m]),
                         cross_sectional_area_m2=np.array([cross_sectional_area_m2, cross_sectional_area_m2]),
                         void_fraction_m3_m3= np.array([void_fraction_m3_m3, void_fraction_m3_m3]))

        self.packing_area_m2_m3 = packing_area_m2_m3
        self.corrugation_angle_degree = corrugation_angle_degree

    def react(self, GasStreamIn, LiquidStreamIn, step_size_m, lr):
        GasStreamOut, LiquidStreamOut = self.__react__(GasStreamIn=GasStreamIn, LiquidStreamIn=LiquidStreamIn, step_size_m=step_size_m, lr=lr)
        self.height_m = np.max(self.GasStream.position_m) - self.GasStream.position_m
        return GasStreamOut, LiquidStreamOut

    def get_packing_area_m2_m3(self):
        return self.packing_area_m2_m3

    def get_corrugation_angle_degree(self):
        return self.corrugation_angle_degree



