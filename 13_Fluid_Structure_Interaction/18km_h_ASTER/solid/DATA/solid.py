#   This file is part of code_saturne, a general-purpose CFD tool.

#   Copyright (C) 1998-2026 EDF S.A.

#   This program is free software; you can redistribute it and/or modify it under
#   the terms of the GNU General Public License as published by the Free Software
#   Foundation; either version 2 of the License, or (at your option) any later
#   version.

#   This program is distributed in the hope that it will be useful, but WITHOUT
#   ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
#   FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
#   details.

#   You should have received a copy of the GNU General Public License along with
#   this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
#   Street, Fifth Floor, Boston, MA 02110-1301, USA.

import math

from code_aster.Commands import *
from code_aster.Coupling import SaturneCoupling
from code_aster import CA

################################################################################
# definition of the coupled cpl
################################################################################

cpl = SaturneCoupling("solid", debug=False)
cpl.init_coupling("fluid")


################################################################################
# setup the simulation
################################################################################
# send signal 6 (abort) to produce a traceback
CA.init(
    comm=cpl.MPI.ASTER_COMM_WORLD,
    debug=False,
    ERREUR=_F(ERREUR_F="ABORT"),
)

R1 = 0.8
Lz = 0.5
Vs = math.pi * R1 * R1 * Lz

Ms = 0.5 * 200
Cs = 0.0
Ks = 25 * Ms

Rho_s = Ms / Vs
E_s = 210.0e9
Nu_s = 0.3

mesh0 = LIRE_MAILLAGE(UNITE=20, FORMAT="MED", PARTITIONNEUR="PTSCOTCH")
mesh = CREA_MAILLAGE(
    MAILLAGE=mesh0, CREA_POI1=_F(GROUP_NO="C_CENTER", NOM_GROUP_MA="C_CENTER")
)

mesh = MODI_MAILLAGE(reuse=mesh, MAILLAGE=mesh, ORIE_PEAU=_F(GROUP_MA_PEAU=("CPL",)))


model = AFFE_MODELE(
    MAILLAGE=mesh,
    AFFE=(
        _F(MODELISATION="3D", PHENOMENE="MECANIQUE", TOUT="OUI"),
        _F(GROUP_MA=("C_CENTER",), PHENOMENE="MECANIQUE", MODELISATION="DIS_T"),
    ),
)

carael = AFFE_CARA_ELEM(
    MODELE=model,
    DISCRET=(
        _F(GROUP_MA="C_CENTER", CARA="K_T_D_N", VALE=(Ks, Ks, Ks)),
        _F(GROUP_MA="C_CENTER", CARA="A_T_D_N", VALE=(Cs, Cs, Cs)),
        _F(GROUP_MA="C_CENTER", CARA="M_T_D_N", VALE=0.0),
    ),
)

mater = DEFI_MATERIAU(ELAS=_F(E=E_s, NU=Nu_s, RHO=Rho_s))
fieldmat = AFFE_MATERIAU(AFFE=_F(MATER=mater, TOUT="OUI"), MODELE=model)

block = AFFE_CHAR_CINE(
    MECA_IMPO=_F(DY=0.0, DX=0.0, TOUT="OUI"),
    MODELE=model,
)

init_depl = CREA_CHAMP(
    TYPE_CHAM="NOEU_DEPL_R",
    OPERATION="AFFE",
    MODELE=model,
    AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(0.0, 0.0, 0.0)),
)

init_vite = CREA_CHAMP(
    TYPE_CHAM="NOEU_DEPL_R",
    OPERATION="AFFE",
    MODELE=model,
    AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(0.0, 0.0, 0.0)),
)

init_acce = CREA_CHAMP(
    TYPE_CHAM="NOEU_DEPL_R",
    OPERATION="AFFE",
    MODELE=model,
    AFFE=_F(TOUT="OUI", NOM_CMP=("DX", "DY", "DZ"), VALE=(0.0, 0.0, 0.0)),
)

list_arch = DEFI_LIST_REEL(DEBUT=0, INTERVALLE=_F(JUSQU_A=100, PAS=0.05))

################################################################################
# define one iteration
################################################################################


class MechanicalSolver:
    """Class that allows to compute one iteration of the coupling.
       This class has to contains at least run() function.

    Attributes:
        result (NonLinearResult): result of the mechanical computation.
        evol_ther (ThermalResult) : evolution of the thermal field.
    """

    def __init__(self, cpl_meca):
        """cpl_meca (ExternalCoupling): coupler."""

        self.cpl = cpl_meca
        self.result = None

    def run_iteration(self, i_iter, current_time, delta_t):
        """Execute one iteration.

        Arguments:
            i_iter (int): Iteration number if the current time_step.
            current_time (float): Current time.
            delta_t (float): Time step.
        """

        fluid = self.cpl.import_fluidLoad(model, current_time)

        fluid_forces = AFFE_CHAR_MECA(MODELE=model, EVOL_CHAR=fluid)

        opts = {}
        if self.result:
            opts["reuse"] = self.result
            opts["RESULTAT"] = self.result
            opts["ETAT_INIT"] = _F(EVOL_NOLI=self.result)
        else:
            opts["ETAT_INIT"] = _F(DEPL=init_depl, VITE=init_vite, ACCE=init_acce)

        previous_time = current_time - delta_t

        self.result = DYNA_NON_LINE(
            MODELE=model,
            CHAM_MATER=fieldmat,
            CARA_ELEM=carael,
            COMPORTEMENT=_F(RELATION="ELAS"),
            EXCIT=(
                _F(CHARGE=block),
                _F(CHARGE=fluid_forces, TYPE_CHARGE="SUIV"),
            ),
            INCREMENT=_F(
                LIST_INST=DEFI_LIST_REEL(VALE=(previous_time, current_time)),
                INST_INIT=previous_time,
            ),
            SCHEMA_TEMPS=_F(FORMULATION="DEPLACEMENT", SCHEMA="NEWMARK"),
            CONVERGENCE=_F(
                RESI_GLOB_RELA=1e-6,
                ITER_GLOB_MAXI=40,
            ),
            ARCHIVAGE=_F(LIST_INST=list_arch),
            **opts,
        )

        displ = self.result.getField("DEPL", self.result.getLastIndex())
        self.cpl.export_displacement(displ)

        velocity = self.result.getField("VITE", self.result.getLastIndex())
        self.cpl.export_velocity(velocity)


################################################################################
# loop on time steps
################################################################################

mech_solv = MechanicalSolver(cpl)

cpl.setup(
    interface=(
        mesh,
        [
            "CPL",
        ],
    )
)

sucess = cpl.run(mech_solv)

if not sucess:
    raise RuntimeError("Fail during coupling.")

RESU = mech_solv.result


DEPL_NODE = RECU_FONCTION(
    RESULTAT=RESU, NOM_CHAM="DEPL", NOM_CMP="DZ", GROUP_NO="C_CENTER"
)

IMPR_FONCTION(
    FORMAT="TABLEAU",
    UNITE=27,
    SEPARATEUR=";",
    COURBE=(_F(FONCTION=DEPL_NODE, MARQUEUR=0),),
)

IMPR_RESU(
    FORMAT="MED",
    UNITE=80,
    RESU=_F(
        RESULTAT=RESU,
    ),
)

FIN()

################################################################################
# Finalize the coupled study - always at the end
################################################################################
cpl.finalize()
