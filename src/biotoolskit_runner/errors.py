"""Typed errors raised by the local runner."""


class RunnerError(Exception):
    """Base exception with a message suitable for a local user interface."""


class ConfigurationError(RunnerError):
    """A required executable or configuration value is unavailable."""


class InputValidationError(RunnerError):
    """An input file or docking parameter is invalid."""


class DockingExecutionError(RunnerError):
    """AutoDock Vina returned a failure or did not create its expected output."""


class DockingTimeoutError(DockingExecutionError):
    """AutoDock Vina exceeded the configured time limit."""


class PreparationExecutionError(RunnerError):
    """Meeko or RDKit could not prepare a receptor or ligand."""


class PreparationTimeoutError(PreparationExecutionError):
    """Meeko exceeded the configured preparation time limit."""


class DockingCancelledError(DockingExecutionError):
    """AutoDock Vina was terminated after a local cancellation request."""
