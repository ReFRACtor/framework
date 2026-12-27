'''Code that framework's active code doesn't use, kept for history or
compatibility (the C++ part is lib/Heritage, see its README). It is not
imported with refractor.framework, import it by name:

    from refractor.framework import heritage

StrategyExecutor, ConfigurationInterface, ConfigurationCreator and output
    Run a retrieval or a simulation described by a configuration file and
    a strategy file, and write the results (the program
    run_rf_config, run_rf_config.py here).
LegacyConnorSolver
    Creator of the old ConnorSolver. creator.retrieval.ConnorSolverMAP is
    the active version.
'''
from .configuration_interface import ConfigurationCreator, ConfigurationInterface
from .legacy_connor_solver import LegacyConnorSolver
from .strategy_executor import StrategyExecutor

__all__ = ["ConfigurationCreator", "ConfigurationInterface", "LegacyConnorSolver", "StrategyExecutor"]
