import collections 
import numpy as np
import astropy.units as u
from astromodels.functions.function import (
    Function1D,
    FunctionMeta
)
import time

from bhjet import RadiationZone
from threeML.io.logging import setup_logger
logger = setup_logger(__name__)

keV2erg = 1.60218e-9
eV2erg = 1.60218e-12


class SingleZonePlugin(Function1D, metaclass=FunctionMeta):
    r"""
    description :
        A simple steady state 1-zone syn/IC model 
    latex : $1zone$
    parameters :
        lg_magnetic_field :
            desc : Turbulent magnetic field (log10, in G)
            initial value : 1
            min : -6
            max : 10
            fix: True
        lg_radius :
            desc : Radius of zone (log10, in cm)
            initial value : 15
            min : 0
            max : 20
            fix: True
        lg_height :
            desc : Height of zone (log10, in cm). Only for geometry=cylinder
            initial value : 15
            min : 0
            max : 20
            fix: True
        lg_bulk_momentum :
            desc : bulk momentum beta*Gamma (log10)
            initial value : -10
            min : -10
            max : 5
            fix: True
        theta_obs :
            desc : viewing angle (in degrees) 
            initial value : 17
            min : 0
            max : 180
            fix: True
        lg_distance :
            desc : distance to source (log10, in kpc)
            initial value : 4
            min : 0
            max : 10
            fix: True
        redshift :
            desc : redshift of source
            initial value : 0.00428
            min : 0
            max : 1000
            fix: True
        lg_electron_number_density :
            desc : electron number density (log10, in cm^-3)
            initial value : 0
            min : -10
            max : 10
            fix: True
        lg_proton_number_density :
            desc : proton number density (log10, in cm^-3)
            initial value : 0
            min : -10
            max : 10
            fix: True
        lg_electron_temperature :
            desc : electron temperature (log10, in keV)
            initial value : 3.5
            min : 0
            max : 10
            fix: True
        lg_proton_temperature :
            desc : proton temperature (log10, in keV)
            initial value : 3.5
            min : 0
            max : 10
            fix: True
        lg_fraction_nonthermal_electrons :
            desc : fraction of non-thermal electrons (log10)
            initial value : -1
            min : -10
            max : 0
            fix: True
        lg_fraction_nonthermal_protons :
            desc : fraction of non-thermal protons (log10)
            initial value : -1
            min : -10
            max : 0
            fix: True
        lg_factor_break_electrons :
            desc : factor of non-thermal electron break momentum (log10)
            initial value : 0
            min : -10
            max : 10
            fix: True
        lg_factor_break_protons :
            desc : factor of non-thermal proton break momentum (log10)
            initial value : 0
            min : -10
            max : 10
            fix: True
        lg_factor_max_energy_electrons :
            desc : factor of non-thermal electron max. momentum (log10)
            initial value : 0
            min : -10
            max : 10
            fix: True
        lg_factor_max_energy_protons :
            desc : factor of non-thermal proton max. momentum (log10)
            initial value : 0
            min : -10
            max : 10
            fix: True
        index_injected_electrons :
            desc : injected spectral index of non-thermal electrons 
            initial value : 2
            min : -10
            max : 10
            fix: True
        index_injected_protons :
            desc : injected spectral index of non-thermal protons 
            initial value : 2
            min : -10
            max : 10
            fix: True
    properties:
        geometry:
            desc: the geometry of the zone
            initial value: sphere
            allowed values:
            - sphere
            - cylinder

    """

    def __init__(self):
        super().__init__()


    def _setup(
            self, Emin_eV=1e-6, Emax_eV=1e12, 
            compton_threshold=1e-5,
            verbosity_level=0, include_counterjet=False, 
            cache_rtol=1e-4):
        self.compton_threshold = compton_threshold
        self.include_counterjet = include_counterjet
        self.verbosity_level = verbosity_level
        self.cache_rtol = cache_rtol

        self.Emin_keV = 1e-3 * Emin_eV
        self.Emax_keV = 1e-3 * Emax_eV
        self.Egrid_keV = 10**np.arange(np.log10(self.Emin_keV), np.log10(self.Emax_keV), 0.1)
        # self.FEgrid_cm2s = 1e-100 * np.ones_like(self.Egrid_keV)

        self.rad = RadiationZone(
            magnetic_field=1, # G
            radius=1e17, # cm
            height=1e15, # cm, irrelevant when geometry=sphere
            geometry="sphere",
            bulk_momentum=1, # beta*Gamma
            theta_obs=17, # degree
            distance=16e3, # kpc
            redshift=0.00428, 
            electron_number_density=1e3, # 1/cm³
            proton_number_density=1, # 1/cm³
            electron_temperature=1e3, # keV
            proton_temperature=1e3, # keV
            fraction_nonthermal_electrons=0.1, 
            fraction_nonthermal_protons=0.1, 
            factor_break_electrons=1, 
            factor_break_protons=1, 
            factor_max_energy_electrons=1, 
            factor_max_energy_protons=1, 
            index_injected_electrons=2, 
            index_injected_protons=2, 
            include_counterjet=True, 
            force_compton_calculation=True, 
            compton_switch=True, # only used when force_compton_calculation=True
            compton_threshold=1e-50, # only used when force_compton_calculation=False
            dlgp_electron = 0.1,
            dlgp_proton = 0.1,
            dlgp_cyclosyn = 0.1,
            dlgp_compton = 0.1,
            # profile_time=True,
            verbosity_level=self.verbosity_level)
        
        # self.bhjet.clear_target_photon_fields()

        self.targets = {}
        # chache 
        self.cached_params = None

    # -------------------------------------------------
    # Target management
    # -------------------------------------------------
    def add_target(self, target, name=None):

        if name is None:
            base = target.__class__.__name__
            i = 0
            while f"{base}_{i}" in self.external_functions:
                i += 1
            name = f"{base}_{i}"

        target._set_target_name(name)

        # remove existing version (only once per target)
        self.rad.remove_target_photon_field(target.get_bhjet_target().target_name)
        self.rad.add_target_photon_field(target.get_bhjet_target().target_name)

        self.targets[name] = target

        return target

    def remove_target(self, name):
        if name not in self.targets:
            print(f"target with name {name} not found in list of targets!")
        else:
            target = self.targets[name]

            self.rad.remove_target_photon_field(target.get_bhjet_target())
            self.targets.pop(name)

    def clear_targets(self):

        for name in list(self.targets.keys()):
            self.remove_target(name)

    # -------------------------------------------------
    # Units
    # -------------------------------------------------
    def _set_units(self, x_unit, y_unit):
        self.lg_magnetic_field.unit = u.dimensionless_unscaled              # log10(B / G)
        self.lg_radius.unit = u.dimensionless_unscaled                      # log10(R / cm)
        self.lg_height.unit = u.dimensionless_unscaled                      # log10(H / cm)
        self.lg_bulk_momentum.unit = u.dimensionless_unscaled               # log10(beta*Gamma)
        self.theta_obs.unit = u.deg
        self.lg_distance.unit = u.dimensionless_unscaled                    # log10(d / kpc)
        self.redshift.unit = u.dimensionless_unscaled
        self.lg_electron_number_density.unit = u.dimensionless_unscaled     # log10(n / cm^-3)
        self.lg_proton_number_density.unit = u.dimensionless_unscaled       # log10(n / cm^-3)
        self.lg_electron_temperature.unit = u.dimensionless_unscaled        # log10(T / keV)
        self.lg_proton_temperature.unit = u.dimensionless_unscaled          # log10(T / keV)
        self.lg_fraction_nonthermal_electrons.unit = u.dimensionless_unscaled
        self.lg_fraction_nonthermal_protons.unit = u.dimensionless_unscaled
        self.lg_factor_break_electrons.unit = u.dimensionless_unscaled
        self.lg_factor_break_protons.unit = u.dimensionless_unscaled
        self.lg_factor_max_energy_electrons.unit = u.dimensionless_unscaled
        self.lg_factor_max_energy_protons.unit = u.dimensionless_unscaled
        self.index_injected_electrons.unit = u.dimensionless_unscaled
        self.index_injected_protons.unit = u.dimensionless_unscaled

    # noinspection PyPep8Naming
    def evaluate(self, 
        x, # energy in keV
        lg_magnetic_field,
        lg_radius,
        lg_height,
        lg_bulk_momentum,
        theta_obs,
        lg_distance,
        redshift,
        lg_electron_number_density,
        lg_proton_number_density,
        lg_electron_temperature,
        lg_proton_temperature,
        lg_fraction_nonthermal_electrons,
        lg_fraction_nonthermal_protons,
        lg_factor_break_electrons,
        lg_factor_break_protons,
        lg_factor_max_energy_electrons,
        lg_factor_max_energy_protons,
        index_injected_electrons,
        index_injected_protons,
    ):

        # x_ in keV
        if isinstance(x, u.Quantity):
            # keep the values
            x_ = x.to(u.keV).value
            # keep the unit
            unit_ = self.y_unit
        else:

            # we do not need to do anything here
            x_ = x

            # this will basically be ignored
            unit_ = 1.0

        # build cache for speed
        current_params = [
            lg_magnetic_field,
            lg_radius,
            lg_height,
            lg_bulk_momentum,
            theta_obs,
            lg_distance,
            redshift,
            lg_electron_number_density,
            lg_proton_number_density,
            lg_electron_temperature,
            lg_proton_temperature,
            lg_fraction_nonthermal_electrons,
            lg_fraction_nonthermal_protons,
            lg_factor_break_electrons,
            lg_factor_break_protons,
            lg_factor_max_energy_electrons,
            lg_factor_max_energy_protons,
            index_injected_electrons,
            index_injected_protons,
        ]
        # include target parameters
        for target in self.targets.values():
            for p in target.parameters.values():
                current_params.append(p.value)

        current_params = np.array(current_params)

        if (
            # first call = no param. valsues cached
            self.cached_params is None
            # executed & cached, target added/deleted -> different number of params. cached
            or len(self.cached_params) != len(current_params)
            # did params actually change significanctly compard to last call?
            or not np.allclose(self.cached_params, current_params, rtol=self.cache_rtol, atol=0)
        ):
                
            # some parameters changed compared to last call
            self.rad.geometry = self.geometry.value  # property, not a parameter
            self.rad.magnetic_field = 10**lg_magnetic_field                    # G
            self.rad.radius = 10**lg_radius                                    # cm
            self.rad.height = 10**lg_height                                    # cm
            self.rad.bulk_momentum = 10**lg_bulk_momentum                      # beta*Gamma
            self.rad.theta_obs = theta_obs                                     # deg
            self.rad.distance = 10**lg_distance                                # kpc
            self.rad.redshift = redshift
            self.rad.electron_number_density = 10**lg_electron_number_density  # cm^-3
            self.rad.proton_number_density = 10**lg_proton_number_density      # cm^-3
            self.rad.electron_temperature = 10**lg_electron_temperature        # keV
            self.rad.proton_temperature = 10**lg_proton_temperature            # keV
            self.rad.fraction_nonthermal_electrons = 10**lg_fraction_nonthermal_electrons
            self.rad.fraction_nonthermal_protons = 10**lg_fraction_nonthermal_protons
            self.rad.factor_break_electrons = 10**lg_factor_break_electrons
            self.rad.factor_break_protons = 10**lg_factor_break_protons
            self.rad.factor_max_energy_electrons = 10**lg_factor_max_energy_electrons
            self.rad.factor_max_energy_protons = 10**lg_factor_max_energy_protons
            self.rad.index_injected_electrons = index_injected_electrons
            self.rad.index_injected_protons = index_injected_protons


            for target in self.targets.values():
                target.update_internal_parameters()
            self.rad.compute_particles()
            self.rad.compute_radiation(self.Egrid_keV*keV2erg)

            self.cached_params = current_params

        self.FEgrid_cm2s = self.rad.get_observed_photon_flux_total()

        bad = ~np.isfinite(self.FEgrid_cm2s) | (self.FEgrid_cm2s < 0)
        self.FEgrid_cm2s[bad] = 1e-99

        SingleZone_flux = np.exp(
            np.interp(
                np.log(x_),
                np.log(self.Egrid_keV),
                np.log(self.FEgrid_cm2s / self.Egrid_keV +1e-100),
                left=-1e100, right=-1e100))

        return unit_ * SingleZone_flux

