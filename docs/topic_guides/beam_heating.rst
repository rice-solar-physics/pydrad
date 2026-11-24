.. _pydrad-topic-guide-electron-beam-heating:

Electron beam heating in HYDRAD
===============================

The electron beam heating module in HYDRAD calculates the energy deposition by a beam of non-thermal
electrons interacting via Coulomb collisions with both charged particles and neutral hydrogen. The code
assumes that the electron beam is characterized by a power law distribution of particles in energy,

.. math::

    \mathcal{F}(E_0, t) = (\delta - 2)\frac{F_{0}(t)}{E_{c}^{2}} \Bigg(\frac{E_{0}}{E_{c}} \Bigg)^{-\delta}

where :math:`\delta` is the power law index (unitless), :math:`F_0` is the energy flux carried by the beam
(:math:`\text{erg}\,\text{s}^{-1}\,\text{cm}^{-2}`), :math:`E_0` (keV) is the initial energy of an electron,
and :math:`E_c` (keV) is the low energy cutoff, the limit below which there are no electrons.  The code input
requires the latter two values in keV, but the HYDRAD code itself actually uses units of erg for these.

The code then solves the equation for a cold thick target, based on the derivation by
:cite:t:`emslie_collisional_1978`.  However, the original derivation assumed that the chromosphere had
uniform ionization, which is not generally true.  HYDRAD actually solves a version that is generalized
to include non-uniform ionization, derived by :cite:t:`hawley_solar_1994`.  The heating rate :math:`Q`
is then given by (their equation 2.10):

.. math::

    Q(N) = \frac{2 \pi q_e^{4} \gamma(N)(\delta - 2)}{2 \mu_0} B_{x_{c}}\Bigg(\frac{\delta}{2},\frac{1}{3}\Bigg)\frac{F}{E_{c}^{2}}\Bigg[\frac{N^{\ast}(N)}{N^{\ast}_{c}}\Bigg]^{-\delta/2}

where :math:`N = \int n ds` is the column density of material along the path length (:math:`\text{cm}^{-2}`),
:math:`q_e` is the electron charge (statC), :math:`\mu_0` is the cosine of initial pitch
angle of the beam (assumed to be 1 or fully beamed in HYDRAD), and :math:`B_{x}(a, b)` is the incomplete Beta
function. :math:`x_c = \frac{N}{N_c}` is the ratio of the column density at a given point to the column density
:math:`N_c` at which an electron with initial energy equal to the low energy cutoff would stop.  If :math:`x_c`
is less than 1, then this equation uses an incomplete beta function, while if :math:`x_c` is greater than or
equal to 1, it uses the complete beta function.  The asterisks refer to a modification to account for the
non-uniform ionization of hydrogen along the path, such that :math:`N^{\ast}(N) = \int_{0}^{N} \frac{\gamma(N')}{\Lambda} dN'`
where :math:`\Lambda \approx 65.1 + 1.5 \ln{E} - 0.5 \ln{n_{H}}` is the Coulomb logarithm, and finally
:math:`\gamma(N) = x \Lambda + (1-x) \Lambda_2`, with :math:`x` the ionized fraction of hydrogen and
:math:`\Lambda_2 = 25.1 + \ln{E}` an effective Coulomb logarithm for collisions with neutrals.
