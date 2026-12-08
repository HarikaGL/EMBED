====================================================================
EMBED: Ensemble MATCONT-Based Detection and Classification of
Bifurcations in Dual Phosphorylation–Dephosphorylation Reaction Networks
====================================================================

Supporting Source Codes and Supplementary Files

This directory contains the source codes, mathematical models,
analytical notebooks, and supplementary material accompanying the
manuscript:

"EMBED: Ensemble MATCONT-Based Detection and Classification of
Bifurcations in Dual Phosphorylation–Dephosphorylation Reaction Networks"


--------------------------------------------------------------------
FILE DESCRIPTIONS
--------------------------------------------------------------------

1. DualPdP2D.txt
----------------

XPPAUT ODE file implementing the reduced two-dimensional
Michaelis–Menten phosphorylation–dephosphorylation (PdP) model.

This model was used for numerical continuation and to generate the
bifurcation diagrams presented in:

• Figure 3B
• Figure 4B
• Figure 5B
• Figure 6C
• Figure 6D

The bifurcation parameter is ATOT.


--------------------------------------------------------------------
2. DualPdPFull.txt
------------------

XPPAUT ODE file implementing the full mechanistic mass-action
phosphorylation–dephosphorylation (PdP) reaction network.

This model was used for numerical continuation and to generate the
bifurcation diagrams presented in:

• Figure 3A
• Figure 4A
• Figure 5A
• Figure 6A
• Figure 6B

The bifurcation parameter is ATOT.


--------------------------------------------------------------------
3. DualPdPVF.m
--------------

MATLAB script used to generate the vector field plots of the reduced
one-dimensional phosphorylation–dephosphorylation (PdP) model.

The script computes the corresponding steady states and generates
the vector field and equilibrium points for the selected kinetic
parameter set and ATOT values.

This script was used to generate the vector field plots presented in:

• Figure 3C–D
• Figure 4C–D
• Figure 5C–D
• Figure 6E–F


--------------------------------------------------------------------
4. Ensemble2D.m
---------------

Main MATLAB implementation of the EMBED framework for ensemble
bifurcation analysis.

The script performs:

• Latin Hypercube Sampling (LHS) of kinetic parameters
• Steady-state computation
• Numerical continuation using MATCONT
• Automatic detection of limit-point (LP) and branch-point (BP)
  singularities
• Branch extension
• Dynamical regime classification
• Ensemble bifurcation analysis
• Figure generation
• Export of sampled parameter sets and summary statistics

This script was used to generate the ensemble bifurcation analyses
presented in:

• Figure 7
• Figure 8
• Figure 9
• Figure 10
• Figure 11

Software requirements:

• MATLAB R2024b Update 6
  (Version 24.2.0.2923080)
• MATCONT Version 7p6

The script should be executed from within the MATCONT 7p6 directory,
or with the MATCONT 7p6 directory as the active working directory,
so that the required continuation functions are accessible.


--------------------------------------------------------------------
5. SotomayersConditions.nb
--------------------------

Mathematica notebook implementing Sotomayor's theorem for evaluating
and classifying codimension-1 and codimension-2 bifurcations in the
reduced PdP model.

The notebook evaluates the analytical conditions associated with:

• Saddle-node bifurcations
• Transcritical bifurcations
• Pitchfork bifurcations


--------------------------------------------------------------------
6. DualPdPJacobiansigns.nb
--------------------------

Mathematica notebook used to derive the Jacobian matrix of the
reduced two-dimensional PdP model and evaluate its Jacobian sign
structure.

The calculations support the analytical network analysis presented
in the manuscript.


--------------------------------------------------------------------
7. Supplementary.pdf
--------------------

Supplementary document containing the mathematical and computational
details supporting the manuscript, including:

• Full mechanistic PdP model
• Reduction to the two-dimensional model
• Generic one-dimensional SNTC and SNPF models
• Sotomayor theorem conditions
• EMBED computational workflow
• Jacobian calculations and sign analysis
• Additional tables
• Supplementary figures


--------------------------------------------------------------------
8. Generic1DS1.m
----------------

MATLAB script implementing the generic one-dimensional normal forms
used to illustrate Saddle-Node–Transcritical (SNTC) and
Saddle-Node–Pitchfork (SNPF) bifurcations.

By selecting the desired normal form, the script computes the
equilibrium branches, determines their stability, and generates the
corresponding bifurcation diagrams and vector field plots.

This script was used to generate:

• Supplementary Figure S1

Development environment:

• MATLAB R2024b Update 6
  (Version 24.2.0.2923080)
• Java OpenJDK 64-Bit Server VM
  11.0.27+6-LTS (Amazon.com Inc.)


--------------------------------------------------------------------
9. MAPK2D.m
-----------

MATLAB function implementing the reduced two-dimensional PdP model
equations used by Ensemble2D.m for MATCONT-based continuation and
bifurcation analysis.

This function is required by Ensemble2D.m and should be placed in the
same working directory or otherwise included in the MATLAB path.


--------------------------------------------------------------------
10. README.txt
--------------

This README file provides descriptions of the supporting source
files, mathematical models, analytical notebooks, and supplementary
material included with the manuscript, together with relevant usage
information.


====================================================================
END OF README
====================================================================