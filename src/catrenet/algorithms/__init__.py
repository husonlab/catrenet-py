"""The algorithms of the CatReNet program."""

from ._util import closure
from .dependencies import (format_molecule_dependencies, format_reaction_dependencies, molecule_dependencies,
                           reaction_dependencies)
from .importance import food_importance, format_food_importance, format_reaction_importance, reaction_importance
from .inhibition import inhibiting_elements, max_u_rafs, mu_caf, mu_caf_multiple, u_raf
from .irreducible import min_iraf, min_irafs, min_raf_generating_element
from .raf import (core_raf, max_caf, max_pseudo_raf, max_raf, quotient_raf, remove_trivial_rafs,
                  strictly_autocatalytic_max_raf, trivial_cafs, trivial_rafs)
from .spontaneous import GreedyGrowResult, greedily_grow_max_caf_to_max_raf, necessarily_spontaneous_in_raf
from .stratification import Stratum, stratification_report, stratify

#: The computations that give a single reaction system, by the names that the command-line tool of the CatReNet
#: program uses for them
ALGORITHMS = {
    "coreRaf": core_raf,
    "maxCaf": max_caf,
    "maxPseudoRaf": max_pseudo_raf,
    "maxRaf": max_raf,
    "iraf": min_iraf,
    "minRafGeneratingElement": min_raf_generating_element,
    "muCaf": mu_caf,
    "quotientRaf": quotient_raf,
    "nontrivialRafs": remove_trivial_rafs,
    "strictlyAutocatalyticMaxRaf": strictly_autocatalytic_max_raf,
    "trivialCafs": trivial_cafs,
    "trivialRafs": trivial_rafs,
    "uRaf": u_raf,
}


def algorithm(name: str):
    """The computation of the given name, see :data:`ALGORITHMS`. Case is ignored."""
    for key, function in ALGORITHMS.items():
        if key.lower() == name.lower():
            return function
    raise ValueError("unknown computation '%s', expected one of: %s" % (name, ", ".join(ALGORITHMS)))


__all__ = [
    "ALGORITHMS", "algorithm", "closure",
    "max_raf", "max_caf", "max_pseudo_raf", "strictly_autocatalytic_max_raf", "trivial_cafs", "trivial_rafs",
    "remove_trivial_rafs", "quotient_raf", "core_raf",
    "min_iraf", "min_irafs", "min_raf_generating_element",
    "mu_caf", "mu_caf_multiple", "u_raf", "max_u_rafs", "inhibiting_elements",
    "food_importance", "reaction_importance", "format_food_importance", "format_reaction_importance",
    "necessarily_spontaneous_in_raf", "greedily_grow_max_caf_to_max_raf", "GreedyGrowResult",
    "reaction_dependencies", "molecule_dependencies", "format_reaction_dependencies", "format_molecule_dependencies",
    "stratify", "stratification_report", "Stratum",
]
