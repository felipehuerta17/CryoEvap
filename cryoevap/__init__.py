from .storage_tanks.tank import Tank
from .cryogens.cryogen import Cryogen

# The JAX/Diffrax tools are optional: importing cryoevap must not require
# them, so the SciPy model works on a plain install.
# Install them with: pip install "cryoevap[jax]"
try:
    from .optimize.param_fit_jax import ParameterFittingJAX
    from .optimize.opti_jax import Opti_jax
except ImportError:  # jax, diffrax or equinox not installed
    pass
