# Ocean slab

This is a slab-type ocean model, sometimes referred to as a qflux-adjusted mixed-layer model.
It is a very simple ocean model consisting of a single motionless layer without advection or diffusion, but possibly including sea ice.  
The model is designed to run in 3 stages:  restoring mode, qflux-adjusted control run mode, and perturbation experiment mode.  The model can also be run in "free mode" with no restoring or qflux adjustments, although this is normally not done.  It can also be run in various other combinations such as qflux-adjusted with further restoring although this is also not normally done.
The ocean-slab is also used in AM4.5 to calculate the solubility of NH4 based on prescribed pH, sst, and salinity, which are then used to calculate emissions of NH3.


## Disclaimer

This repository is not an official communication of the [National
Oceanic and Atmospheric Administration](https://www.noaa.gov/), or the
[United States Department of Commerce](https://www.commerce.gov/). All
NOAA GitHub project code is provided on an ‘as is’ basis and the user
assumes responsibility for its use. Any claims against the Department
of Commerce or Department of Commerce bureaus stemming from the use of
this GitHub project will be governed by all applicable Federal law.
Any reference to specific commercial products, processes, or services
by service mark, trademark, manufacturer, or otherwise, does not
constitute or imply their endorsement, recommendation or favoring by
the Department of Commerce. The Department of Commerce seal and logo,
or the seal and logo of a DOC bureau, shall not be used in any manner
to imply endorsement of any commercial product or activity by DOC or
the United States Government.