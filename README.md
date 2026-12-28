# mfs_multilayer_media
MATLAB codebase used to produce numerical experiment results for the the article Method of Fundamental Solutions for Maxwell's Equations in Bi-Periodic Multilayered Media published in the Journal of Computational Physics. 

Jared Weed, Bowei Wu, Jingfang Huang, Min Hyung Cho,  
Method of fundamental solutions for Maxwell’s equations in bi-periodic multilayered media,  
Journal of Computational Physics,  
Volume 569, Part 2,  
2027,  
115486,  
ISSN 0021-9991,  
https://doi.org/10.1016/j.jcp.2026.115486.  
(https://www.sciencedirect.com/science/article/pii/S002199912600834X)  
Abstract: In this paper, we present an accurate numerical method for the time-harmonic Maxwell’s equations for bi-periodic multilayered media with quasi-periodic incident waves using the Method of Fundamental Solutions in conjunction with a periodization scheme. Following an approach used in acoustic scattering problems, the electric and magnetic fields in each layer are expressed as a sum of near and distant interactions. The near interaction comprises interactions between the unit cell and its nearest neighboring copies, while the distant interaction is approximated by proxy source points placed on spheres surrounding the unit cell. Imposing continuity of tangential components at the layer interface, quasi-periodicity conditions on the unit-cell walls, and Rayleigh-Bloch radiation conditions yields a system of equations for the unknown coefficients, which are determined using a Schur complement and a backward-stable solver. The scheme is verified against known solutions, exhibiting exponential convergence with flux errors approaching 10−12 for both single and multiple interfaces, while remaining robust at Wood anomalies. An example with 40 interfaces is presented to demonstrate the solver’s performance. These results demonstrate the potential for extending this method to fast and accurate boundary integral equation solvers for many cutting-edge applications involving a large number of layers in electromagnetics and optics.
Keywords: Multilayered media; Maxwell’s equations; Periodic boundary condition; Green’s functions; Method of fundamental solutions
