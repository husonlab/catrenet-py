"""catrenet: algorithms for (auto-)catalytic reaction networks.

The Python companion of the CatReNet program (https://github.com/husonlab/catrenet). It provides the algorithms
of the program, and reads and writes the same files.

    >>> import catrenet
    >>> system = catrenet.parse('''
    ... Food: f1, f2
    ... r1 : f2 [f1,p3] -> p1
    ... r2 : p1 [f2] -> p2
    ... r3 : p2 [p1] -> p3
    ... ''')
    >>> catrenet.max_raf(system).reaction_names
    ['r1', 'r2', 'r3']
"""

from . import examples, formats, networks, validation
from ._version import __version__
from .algorithms import (ALGORITHMS, GreedyGrowResult, Stratum, algorithm, closure, core_raf, food_importance,
                         format_food_importance, format_molecule_dependencies, format_reaction_dependencies,
                         format_reaction_importance, greedily_grow_max_caf_to_max_raf, inhibiting_elements,
                         max_caf, max_pseudo_raf, max_raf, max_u_rafs, min_iraf, min_irafs,
                         min_raf_generating_element, molecule_dependencies, mu_caf, mu_caf_multiple,
                         necessarily_spontaneous_in_raf, quotient_raf, reaction_dependencies, reaction_importance,
                         remove_trivial_rafs, stratification_report, stratify, strictly_autocatalytic_max_raf,
                         trivial_cafs, trivial_rafs, u_raf)
from .examples import load as load_example
from .formats import CRSFormatError, detect_notation, parse, read, to_string, write
from .model import FORMAL_FOOD, Direction, Reaction, ReactionSystem
from .networks import (Network, association_network, full_network, network, precedence_network,
                       reactant_association_network, stratification_network)
from .polymer import polymer_model
from .validation import check

__all__ = [
    "__version__",
    # model
    "Reaction", "ReactionSystem", "Direction", "FORMAL_FOOD",
    # files
    "read", "parse", "write", "to_string", "detect_notation", "CRSFormatError", "load_example", "examples",
    "formats",
    # algorithms
    "ALGORITHMS", "algorithm", "closure",
    "max_raf", "max_caf", "max_pseudo_raf", "strictly_autocatalytic_max_raf", "trivial_cafs", "trivial_rafs",
    "remove_trivial_rafs", "quotient_raf", "core_raf",
    "min_iraf", "min_irafs", "min_raf_generating_element",
    "mu_caf", "mu_caf_multiple", "u_raf", "max_u_rafs", "inhibiting_elements",
    "food_importance", "reaction_importance", "format_food_importance", "format_reaction_importance",
    "necessarily_spontaneous_in_raf", "greedily_grow_max_caf_to_max_raf", "GreedyGrowResult",
    "reaction_dependencies", "molecule_dependencies", "format_reaction_dependencies", "format_molecule_dependencies",
    "stratify", "stratification_report", "Stratum",
    # networks
    "Network", "network", "networks", "full_network", "association_network", "reactant_association_network",
    "precedence_network", "stratification_network",
    # other
    "polymer_model", "check", "validation",
]
