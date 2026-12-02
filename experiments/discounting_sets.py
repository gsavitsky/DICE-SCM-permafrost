"""
Standard discounting set. DICE 2023 utility discounting: rate of time preference rartp = exp(rho + beta_clim * pi) - 1
with pi = 0.05, elasticity of marginal utility eta, plus DICE 2023's consumption-uncertainty term.
"Undiscounted" (used only for timing) means a weight of 1 on every year's marginal damage.
EPA 2023 rho-eta pairs: EPA (2023) Report on the Social Cost of Greenhouse Gases, Table 2.4.2 (Rennert et al. 2022b),
used here with beta_clim = 0; EPA calibrated them to 1.5 / 2.0 / 2.5% near-term rates under stochastic RFF-SP growth.
"""
import math

PI = 0.05
STANDARD = [  # label, rho, beta_clim, eta
    ('DICE 2023 default', 0.001, 0.5, 0.95),
    ('beta_clim = 0', 0.001, 0.0, 0.95),
    ('EPA 2023 rho-eta pair (1.5% target)', 0.0001, 0.0, 1.02),
    ('EPA 2023 rho-eta pair (2.0% target)', 0.0020, 0.0, 1.24),
    ('EPA 2023 rho-eta pair (2.5% target)', 0.0046, 0.0, 1.42),
]


def disc_cfg(rho, beta, eta):
    import dice2023 as D
    return dict(rartp=math.exp(rho + beta * PI) - 1, eta=eta, a2=D.A2_STD)
