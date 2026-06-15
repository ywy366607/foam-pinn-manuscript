# **LBfoam: An open-source software package for the simulation of foaming using the Lattice Boltzmann Method\*,$^{\star \star}$**

<img src="images/1-15.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Mohammadmehdi Ataei** $^{\text{a}}$, **Vahid Shaayegan** $^{\text{a}}$, **Franco Costa** $^{\text{b}}$, **Sejin Han** $^{\text{c}}$, **Chul B. Park** $^{\text{a}}$, **Markus Bussmann** $^{\text{a,*}}$

$^{\text{a}}$ *Department of Mechanical & Industrial Engineering, University of Toronto, 5 King's College Rd, Toronto, ON M5S 3G8, Canada*

$^{\text{b}}$ *Autodesk, Inc., 259-261 Colchester Rd., Kilsyth, VIC 3137, Australia*

$^{\text{c}}$ *Autodesk, Inc., 2353 North Triphammer Rd., Ithaca, NY 14850, USA*

**ARTICLE INFO**

A B S T R A C T

**Article history:**
Received 11 June 2020
Received in revised form 23 September 2020
Accepted 20 October 2020
Available online 28 October 2020

**Keywords:**
Foaming
Lattice Boltzmann Method
Bubble growth
Gases and fluids
Complex fluids
Free surface flow

This paper presents a 2D/3D Free Surface Lattice Boltzmann Method simulation package called LBfoam for the simulation of foaming processes. The model incorporates the essential physics of foaming phenomena: gas diffusion into nucleated bubbles, bubble dynamics and coalescence, surface tension, the stabilizing disjoining pressure between bubbles, and Newtonian and non-Newtonian rheological models. The software can simulate the growth and interaction of bubbles, and predict final foam structures. The implementation is based on the Palabos library (in C++), which enables large-scale parallel simulations. The software is freely available under the GNU Affero General Public License version 3.

**Program title:** LBfoam

CPC Library link to program files: https://doi.org/10.17632/zgxfx6xk4t.1
Developer's repository link: https://github.com/mehdiataei/LBfoam
Code Ocean capsule: https://codeocean.com/capsule/8471850
Licensing provisions: Affero General Public License (AGPL) v3
Programming language: C++

## **1. Introduction**

Foams are used in a wide range of products in the automotive [1], aerospace [2], furniture [3], packaging and insulation industries [4] due to desired mechanical characteristics such as

© 2020 Elsevier B.V. All rights reserved

**Nature of problem:** Foaming is a process by which nucleated gas bubbles expand in liquid media such as a molten polymer or a liquid metal to create a cellular structure, which has many applications in industries such as automotive, aerospace, furniture and packaging. This comprehensive simulation model for foaming allows industry to determine optimum foaming conditions more quickly and more accurately, while providing a platform for researchers to study phenomena observed in foaming.

**Solution method:** LBfoam implements a 2D/3D Free Surface Lattice Boltzmann Method (FSLBM) solver that can simulate various foaming phenomena. The model couples the Navier-Stokes and the advection-diffusion equations, and incorporates all essential aspects of foaming such as the growth and interaction of bubbles. All routines are written in C++ and are parallelized using the Message Passing Interface (MPI) library.

☆ The review of this paper was arranged by Prof. Hazel Andrew.

☆☆ This paper and its associated computer program are available via the Computer Physics Communication homepage on ScienceDirect (http://www.sciencedirect.com/science/journal/00104655).

* Corresponding author.
E-mail address: bussmann@mie.utoronto.ca (M. Bussmann).

weight reduction, improved strength per weight, and energy absorption. Foams are formed by nucleation and growth of gas bubbles in a liquid medium. Initially either, a metered amount of gas is dissolved in the liquid, or the gas is produced by a foaming agent that is mixed with the liquid. A rapid drop in solubility (e.g. induced by a pressure drop) gives rise to nucleated gas bubbles, which grow due to the diffusion of gas molecules from the liquid [5]. Ultimately, bubbles are separated by thin liquid regions (lamellae), forming a cellular structure. Simulating this foaming process is essential for developing foam structures with desired properties as, for example, homogeneous foams tend to improve the mechanical strength per weight of a final structure [6,7].

Developing a numerical model for foam evolution is challenging due to the complexity of the physical phenomena. There have been many attempts in the literature to model the foaming process by introducing simplifications. Various single bubble models (i.e., the “Cell Model”) estimate the growth rate of an isolated bubble as a 1D diffusion problem, but they neglect bubble interactions and assume that the foam is a periodic array of spherical bubbles (e.g. [5,8–12]). A comparison of these models can be found in [13]. In a number of 2D models, the transport equations are solved for only one section of a lamella separating adjacent bubbles, by assuming that the bubbles are organized in known arrangements such as hexagonal arrays [14,15]. The arbitrary Lagrangian-Eulerian sharp interface algorithm has also been used to simulate bubble growth in 2D [16], although this model is prone to errors for large bubble deformations and cannot capture bubble coalescence and rupture. The Shan-Chen model [17] based on the Lattice Boltzmann Method (LBM) has shown promising results for the simulation of bubble growth and interaction for small liquid-gas density ratios [18].

There is another class of foaming simulations over much larger length scales, where the interest is not individual bubble growth and interactions, but rather to model foam flow into a given mold geometry, i.e. mold-filling. These models omit details of foaming at the bubble-scale, but use bubble scale models to extract certain constants and information that are then incorporated into particle tracers, surrogate models, or population balance equations, to approximate the effects of bubble growth on macroscale fluid properties such as fluid density and viscosity (e.g. [19,20]).

Here we present a foaming simulation software, which is a modified version of the Free Surface Lattice Boltzmann Method (FSLBM) that is originally developed to model fluid flows when a large fraction of a domain is occupied by gas [21–30]. The pressure and gas content of each bubble is monitored throughout the simulation, and sudden topological variations due to bubble coalesce, splitting, merging, and bursting are accounted for. The numerical model couples the gas advection-diffusion with the fluid flow model, for which bubble interfaces are arbitrarily-shaped immersed boundaries at which gas concentration must be specified. A short-range force between bubble interfaces (i.e. disjoining pressure) is considered to allow formation of stable lamella between bubbles.

This simulation model encompasses all of the essential physics of foaming, and can be used to analyze 2D and 3D foaming processes such as polymer foam injection molding and metal foaming for prediction of the final foam structure, and for understanding phenomena such as topological changes (e.g. bubble coalescence), the occurrence of foam drainage, and the dissolution of bubbles.

The most closely related work is that of Körner et al. [23] on a 2D FSLBM foaming model. They simulated the expansion of gas bubbles in molten aluminum, and studied the influence of viscosity, surface tension, and mold constraints on the final structure of a foam. Since their source code is not publicly available, the scope and capabilities of the model are not known. And although a 3D version of the model has been developed [24], advection-diffusion of gas is not included, and bubble growth is modeled by increasing bubble gas content in proportion to bubble surface area.

The software presented here extends the Palabos library [31] in a non-intrusive way, so that the user can easily access useful features of Palabos including efficient MPI parallelization for large-scale simulations, access to various collision operators, the use of complex geometries for the simulation domain using STL meshes, different viscosity models such as Newtonian, Smagorinsky, and Carreau-Yasuda, and various boundary conditions.

In the remainder of the paper, we present our formulation of FSLBM for foaming, followed by several validation and simulation results of different foaming phenomena.

## **2. Free surface lattice Boltzmann Method**

The Lattice Boltzmann Method (LBM) is widely used to perform CFD simulations. The Chapman–Enskog expansion [32] shows that a discretized Boltzmann equation with a collision kernel ($\hat{C}$) can solve the incompressible Navier–Stokes equations for fluid flow. The discretized lattice Boltzmann equation reads
$$
f_i(\vec{x} + \vec{e}_i \delta_t, t + \delta_t) = f_i(\vec{x}, t) + \hat{C}(\vec{x}, t) \tag{1}
$$
where particle distribution function (PDF) for each lattice direction at time $t$ is given by $f_i(\vec{x}, t)$. $\delta_t$ is the timestep. In LBM, space is discretized with square (in 2D) or cubic lattices (in 3D) with a finite set of $N$ discrete lattice velocities $\vec{e}_i$ ($i = 0, \dots, N-1$). For example, in 2D and 3D, one can use D2Q9 and D3Q19 lattices, respectively. The velocity sets for the D3Q19 lattice are:
$$
\vec{e}_i^\top = \begin{cases} 
(0, 0, 0), & i = 0 \\
(\pm 1, 0, 0), (0, \pm 1, 0), (0, 0, \pm 1), & i = 1, 2, 3, 4, 5, 6 \\
(\pm 1, \pm 1, 0), (\pm 1, 0, \pm 1), (0, \pm 1, \pm 1) & i = 7, \dots, 18
\end{cases} \tag{2}
$$

Fig. 1 shows the lattices and their respective weights $w_i$. The spatial resolution of a domain in 3D corresponds to the lattice width $\delta_l$, so that a box of length $l_x$, $l_y$ and $l_z$ is comprised of $\frac{l_x}{\delta_l}$, $\frac{l_y}{\delta_l}$ and $\frac{l_z}{\delta_l}$ cells. We use $\delta_l = \delta_t = 1$ for simplicity.

Eq. (1) can be decomposed into collision and streaming steps:
**Collision :** $f_i^c(\vec{x}, t) = f_i(\vec{x}, t) + \hat{C}(\vec{x}, t) \tag{3}$

**Streaming :** $f_i(\vec{x} + \vec{e}_i, t + 1) = f_i^c(\vec{x}, t) \tag{4}$

where $f_i^c$ denotes the post-collision PDF. The collision operator $\hat{C}$ is often replaced by the Bhatnagar–Gross–Krook (BGK) model for isothermal systems with an external force term $F_i$ [33]:
$$
\hat{C}(\vec{x}, t) = -\frac{1}{\tau} \left( f_i(\vec{x}, t) - f_i^{eq}(\vec{x}, t) \right) + F_i \tag{5}
$$
where $\tau$ is the time interval between particle collisions. The equilibrium distribution function $f_i^{eq}$ is the truncated second-order Taylor expansion of the Maxwell distribution function with respect to flow velocity $\vec{u}$:
$$
f_i^{eq}(\rho, \vec{u}) = \rho w_i \left( 1 + \frac{\vec{e}_i^\top \vec{u}}{c_s^2} + \frac{(\vec{e}_i^\top \vec{u})^2}{2c_s^4} - \frac{\vec{u}^2}{2c_s^2} \right) \tag{6}
$$
$\rho$ is the density and $c_s$ is the speed of sound, that has a value of $1/\sqrt{3}$ for the D2Q9 and D3Q19 lattices. Both $\rho$ and $\vec{u}$ are functions of $\vec{x}$ and $t$. The force term $F_i$ in Eq. (5) accounts for external forces such as gravity $g$. For an external force density generating an acceleration $\vec{a}$, we have [33]:
$$
F_i = w_i \left( 1 - \frac{1}{2\tau} \right) \left( \frac{\vec{e}_i^\top \vec{u}}{c_s^4}\vec{e}_i - \frac{\vec{u} - \vec{e}_i}{c_s^2} \right) \cdot \vec{a} \tag{7}
$$

Palabos provides access to several other collision operators including the Multiple-Relaxation-Time (MRT), Two-Relaxation-Time (TRT), Regularized Lattice Boltzmann (RLB), and the Entropic Lattice Boltzmann (ELB) models, that can be used instead of the BGK model. A comparative study of these models can be found in [34].

The macroscopic quantities $\rho$ and $\vec{u}$ are calculated by summation of PDFs:
$$
\rho(\vec{x}, t) = \sum_{i=0}^{N} f_i \tag{8}
$$
$$
\vec{u}(\vec{x}, t) = \frac{1}{\rho} \left( \sum_{i=0}^{N} f_i \vec{e}_i + \frac{1}{2} \cdot \vec{a} \right) \tag{9}
$$

<img src="images/3-3.png" style="zoom:70%; display: block; margin: 0 auto;" />

(a) D2Q9 lattice. $w_0 = 4/9$, $w_1, \dots, w_4 = 1/9$, $w_5, \dots, w_9 = 1/36$.

<img src="images/3-13.png" style="zoom:70%; display: block; margin: 0 auto;" />

(b) D3Q19 lattice. $w_0 = 1/3$, $w_1, \dots, w_6 = 1/18$, $w_7, \dots, w_{18} = 1/36$.

**Fig. 1.** 2D and 3D lattices that are used to solve the Navier–Stokes equation using LBM

and pressure is proportional to the density:
$$
p(\vec{x}, t) = \rho(\vec{x}, t) c_s^2 \tag{10}
$$
The bounce-back scheme [35] is used at wall nodes, meaning that particles colliding with a wall have their momentum reversed, which translates to a no-slip boundary condition.

### **2.1. Interface capturing**

gas cells ($\alpha = 0$) interface cells ($0 < \alpha < 1$)

<img src="images/3-16.png" style="zoom:70%; display: block; margin: 0 auto;" />

Interfaces between gas and liquid phases in a foam are captured using a volume-of-fluid (VOF) method, where a dimensionless scalar variable $\alpha$ is introduced to track the motion of interfaces throughout the computational domain by solving a pure advection transport equation:

$$
\frac{\partial \alpha}{\partial t} + \mathbf{u} \cdot \nabla \alpha = 0 \tag{11}
$$

$\alpha$ is equal to one in liquid cells, zero in gas cells, and it has a value between zero and one in all interface cells (see Fig. 2):

$$
\alpha = \begin{cases} 0, & \forall \vec{x} \in G \\ 1, & \forall \vec{x} \in L \\ 0 < \alpha < 1 & \forall \vec{x} \in I \end{cases} \tag{12}
$$

$G$, $L$, and $I$ represent gas, liquid, and interface cells, respectively.

Here, instead of solving Eq. (11) explicitly, we use a fast mass tracking algorithm [24] that is commonly used in FSLBM simulations, which takes advantage of the evolution of PDFs to track $\alpha$ in the domain. In this algorithm, $\alpha$ is defined as:

$$
\alpha = \frac{M}{\rho \delta_l^3} \tag{13}
$$

where $M$ is the liquid mass in a cell.

The value of $\alpha(\vec{x}, t+1)$ is found by calculating the mass exchange between neighboring cells $\vec{x}$ and $\vec{x} + \vec{e}_i$:

$$
\alpha(\vec{x}, t+1) = \alpha(\vec{x}, t) + \frac{1}{\rho(\vec{x}, t)} \sum_{i=0}^{N} \Theta(f_i(\vec{x}+\vec{e}_i, t) - f_i(\vec{x}, t)) \tag{14}
$$

where $\bar{i} = -i$. The parameter $\Theta$ in Eq. (14) weights the mass exchange between two interface cells by their average volume fraction:

$$
\Theta = \begin{cases} 0, & \vec{x} + \vec{e}_i \in G \\ 1, & \vec{x} + \vec{e}_i \in L \\ \frac{1}{2} \left( \alpha(\vec{x}, t) + \alpha(\vec{x}+\vec{e}_i, t) \right) & \vec{x} + \vec{e}_i \in I \end{cases} \tag{15}
$$

**Fig. 2.** Demonstrating the VOF scalar field

Eq. (14) conserves mass locally since the mass that leaves one cell is distributed to neighboring cells. An interface cell becomes a liquid cell when $\alpha(\vec{x}, t) \ge 1$, and an interface cell becomes an empty cell when $\alpha(\vec{x}, t) \le 0$. Where there is an excess or shortage of mass in a cell (i.e. $\alpha(\vec{x}, t) > 1$ or $\alpha(\vec{x}, t) < 0$), the surplus or shortage is uniformly distributed to neighboring interface cells.

### 2.2. *Free surface formulation*

The liquid–gas interaction is modeled as a free surface. Since the ratios of liquid to gas density and viscosity are often very large, the hydrodynamics of the gas phase are ignored for simplicity. Only the influence of the pressure of the gas phase is considered. Due to the simplicity and computational benefits, FSLBM has been extensively studied in a broad range of applications [36–40]. The FSLBM formulation presented here is based on Körner et al. [24].

The free surface simplification means that the lattice Boltzmann equation is not solved for in the gas cells. As a result, in the streaming step (Eq. (4)), the PDFs arriving from gas cells are undefined in interface cells. These undefined PDFs ($f_i^u$) are imposed such that the pressure boundary condition at the free surface is enforced, and so that the velocity of gas cells is equal to the adjacent liquid velocity $\tilde{u}_l$. For this purpose, the unknown distribution functions at the interface are set as [24]:
$$
f_i^u(\vec{x} - \vec{e}_i, t + 1) = f_i^{eq}(\rho_g, \tilde{u}_l) + f_i^{eq}(\rho_g, \tilde{u}_l) - f_i(\vec{x} - \vec{e}_i, t + 1) \tag{16}
$$

The effect of surface tension is considered in the model by modifying the gas density $\rho_g$ in Eq. (16) [24]:
$$
\rho_g = \frac{p_g - 2\gamma\kappa(\vec{x})}{c_s^2} \quad \vec{x} \in I \tag{17}
$$

$\gamma$ is the surface tension, and $\kappa(\vec{x})$ is the local curvature. Palabos provides different methods for curvature calculation, including using the gradient of a smoothed $\alpha$ scalar field [41], and a height function [42]. In Eq. (17), gas pressure $p_g$ for each individual bubble $i$ is given by the ideal gas law:

$$
p_g^i = \frac{m_g^i \mathscr{R} T}{V^i} \tag{18}
$$

where $m_g^i$, $\mathscr{R}$, $T$, and $V^i$ are the mass of a bubble, gas constant, temperature, and volume of a bubble.

### 2.3. *Viscosity*

In the collision operator (Eq. (5)), $\tau$ is related to kinematic viscosity $\nu$ by [33]

$$
\nu = c_s^2 \left( \tau - \frac{1}{2} \right) \tag{19}
$$

For a Newtonian fluid, $\tau$ is a constant. For shear thinning polymers, the Carreau-Yasuda model [43] can be used. In this model, the apparent viscosity $\mu$ is given by

$$
\frac{\mu - \mu_\infty}{\mu_0 - \mu_\infty} = \left( 1 + (\lambda \dot{\gamma})^a \right)^{\frac{n-1}{a}} \tag{20}
$$

where $n$, $a$, and $\lambda$ are empirically-determined material coefficients, and $\mu_0$ and $\mu_\infty$ are zero-shear viscosity and the viscosity at infinite shear-rate. In terms of $\tau$, Eq. (20) can be written as:

$$
\frac{\tau - \tau_\infty}{\tau_0 - \tau_\infty} = \left( 1 + (\lambda \dot{\gamma})^a \right)^{\frac{n-1}{a}} \tag{21}
$$

## **3. Foaming model**

### **3.1. Advection-diffusion**

The advection and diffusion of the dissolved gas $c$ within the liquid and into bubbles are governed by an advection-diffusion equation:
$$
\frac{\partial c}{\partial t} + \nabla \cdot (c\mathbf{u}) = \nabla \cdot (D\nabla c) + q \tag{22}
$$
where $q$ is a source term that takes into account gas generation due to, for example, chemical reactions. This equation is solved using another distribution function $g_i(\vec{x}, t)$, such that the summation of $g_i$ gives the gas concentration (in terms of mass fraction) at location $\vec{x}$ at time $t$:
$$
c(\vec{x}, t) = \sum_{i}^{N} g_i(\vec{x}, t) \tag{23}
$$
The lattice Boltzmann equation for the evolution of $g_i(\vec{x}, t)$ is given by:
$$
g_i(\vec{x} + \vec{e}_i, t+1) = g_i(\vec{x}, t) + \frac{1}{\tau_g} \left( g_i^{eq}(\vec{x}, t) - g_i(\vec{x}, t) \right) + w_i q \tag{24}
$$
We solve the advection-diffusion equation using lattices with fewer velocity vectors [44]: on D2Q5 (in 2D) or D3Q7 (in 3D) lattice topologies, that coincide with the fluid flow lattices. This calculation requires less computational time because of the reduced number of velocities. $\tau_g$ is the relaxation time for the advection-diffusion equation, which relates to the diffusion constant $D$ of the gas in the liquid according to the following equation [44]:
$$
D = c_s^2 \left( \tau_g - \frac{1}{2} \right) \tag{25}
$$

where $c_s^2$ is equal to 1/3 and 1/4 for the D2Q5 and D3Q7 lattices, respectively. The equilibrium distribution in the advection-diffusion equation is given by [44]:

$$
g_i^{eq}(\vec{x}, t) = w_i c(\vec{x}, t) \left(1 + \frac{\vec{e}_i^\top \vec{u}}{c_s^2}\right) \tag{26}
$$

where $\vec{u}$ is calculated from Eq. (9).

The amount of gas diffusing into bubble $i$, $\Delta m_g^j$, is calculated based on the concentration gradient at the liquid-bubble interface:

$$
\Delta m_g^j = \rho \sum_{\vec{x} \in l^j} \left( \sum_{\vec{x}+\vec{e}_i \in F} [g_i(\vec{x}+\vec{e}_i, t) - g_i(\vec{x}, t)] - c(\vec{x}, t)[\alpha(\vec{x}, t) - \alpha(\vec{x}, t-1)] \right) \tag{27}
$$

where $l^j$ is the liquid-gas interface of bubble $j$. The last term in Eq. (27) deducts the pure advection portion of gas transport, which is not diffused into the bubble [45].

### **3.2.** *Henry's law boundary condition*

In many foam media such as polymers, the concentration of gas at a bubble interface obeys Henry's law, which expresses a linear relationship between pressure and gas concentration:

$$
c(\vec{x}, t) = k_H p_g \quad \forall \vec{x} \in I \tag{28}
$$

Similar to Eq. (16), this boundary condition is enforced by setting the unknown distribution coming from the gas cells $g_i^u$ to

$$
g_i^u(\vec{x}, t+1) = g_i^{eq}(c, \vec{u}_l) + g_i^{eq}(c, \vec{u}_l) - g_i(\vec{x}, t+1) \tag{29}
$$

where $c$ is given by Eq. (28) [24].

### **3.3. Disjoining pressure**

To stabilize the lamella between bubbles, a disjoining pressure $\Pi$ is assumed to be active within a maximum distance $d_{max}$ between two different bubble interfaces, with a linear dependence on the distance between the interface cells $d$ [24]:

$$
\Pi = \begin{cases} 0 & d \geq d_{max} \\ k_\Pi (1 - \frac{d}{d_{max}}) & d < d_{max} \end{cases} \tag{30}
$$

where $k_\Pi$ is a constant. In this work, the disjoining pressure is active up to four lattice cells i.e., $d_{max} = 4l_l$.

This disjoining pressure is a repulsive force that resists bubble coalescence and can stabilize a lamella. Physically, $\Pi$ originates from the variation of Gibbs free energy with the distance $d$ between two interfaces that correspond to different bubbles [46,47]. Similar to the surface tension implementation, the disjoining pressure is added to $\rho_g$:

$$
\rho_g = \frac{p_g - 2\gamma\kappa(\vec{x}) - \Pi}{c_s^2} \quad \vec{x} \in I \tag{31}
$$

Calculating $\Pi$ is a two-step process as shown in Fig. 3. First, for each interface cell, a traversal ray tracing algorithm [48] is used to move along the bubble $i$ interface normal $\vec{n}$ as far as $d_{max}$, in search of an interface belonging to another bubble $j$. If an interface cell is detected, $d'$ is calculated as the width of the traversed cells minus $1-\alpha$, and projecting that distance along the normal vector to find $d+d^*$. The distance $d$ is then determined by subtracting the distance from the center of the interface cell to the interface $d^*$, which is calculated by geometrically reconstructing the interface of the bubble using a piecewise linear interface construction (PLIC) [49].

<img src="images/5-4.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 3.** Calculating the distance between two interfaces belonging to adjacent bubbles. The reconstructed interface is shown in red. (For interpretation of the references to color in this figure legend, the reader is referred to the web version of this article.)

A full description of the implementation of the ray tracing algorithm is given in Appendix A. Since we use cubic or square lattices, we use the explicit analytical expressions developed by Scardovelli and Zaleski [50] for PLIC calculations based on the implementations provided in Ref. [51], which are faster than iterative methods.

Fig. 4 shows the effect of $\varPi$ on lamella stabilization between two growing bubbles. In all the three cases, the initial parameters are identical, except for the value of $k_{\varPi}$ that regulates the strength of $\varPi$. The growing of the bubbles draws the bubbles together until at $t = 1400$, in the absence of a disjoining pressure ($k_{\varPi} = 0$), the bubbles coalesce upon contact (the exact timestamp is not shown in Fig. 4), and no stable lamella forms. At $k_{\varPi} = 0.02$ other forces overcome the disjoining pressure and the bubbles still coalesce, but the disjoining pressure delays the coalescence until $t = 1700$. At $k_{\varPi} = 0.032$, the disjoining pressure is strong enough to prevent coalescence, and so a stable lamella forms between the bubbles.

While $k_{\varPi}$ controls the strength of $\varPi$, $d_{max}$ controls the range of influence. Given a constant $k_{\varPi} = 0.032$, we investigated the effect of $d_{max}$ on the formation and thickness of a lamella. As shown in Fig. 5, at $d_{max} = 2\delta_l$, $d_{max}$ has such a narrow range of influence that the bubbles coalesce before any stable lamella is formed. The minimum value of $d_{max}$ allowing formation of

the lamella is found to be $d_{max} = 3\delta_l$. As $d_{max}$ increases, the interfaces influence each other from a greater distance and the lamella becomes thicker. In Appendix B, we show how varying $d_{max}$ can affect a foam structure with many bubbles. A large $d_{max}$ may prohibit coalescence of bubbles and produce flatter lamellae.
The formation of lamella is more apparent in a system with multiple bubbles. Fig. 6 shows a number of bubbles ascending in a bubble column due to buoyancy. Although 18 bubbles coalesce, the disjoining pressure eventually stabilizes the lamella between the remaining bubbles and enables the formation of a cellular structure near the liquid surface.

### **3.4. Nucleation**

The location and radius of nucleated bubbles must be specified at the beginning of each simulation. A nucleation probability field (derived on the basis of a nucleation model) may be used to specify the distribution and initial radius of the nucleated bubbles, as shown in Fig. 7. If we pick random points in the domain, the nucleated bubbles may overlap, as the bubbles are disks (2D) or spheres (3D), not points. For this purpose, a Poisson Disk Sampling algorithm is implemented based on the work of [52], which enforces that the distance between selected nucleation sites be at least equal to the radius of the bubbles plus one $\delta_l$. Bubbles can also be distributed in an “organized” fashion (see Fig. 7).

The initial configuration of the bubbles has a major effect on the final structure of the foam. Section 4.5 presents an example of the effect of different initial bubble distributions.

### 3.5. Software structure

**Fig. 8** shows the directory structure of the LBfoam library. Many of the LBfoam functions and classes either call or extend the Palabos library classes. The Palabos open source framework provides basic tools for parallelization of LBM simulations using Message Passing Interface (MPI) and Lattice Boltzmann solvers. LBfoam is written in a non-intrusive manner with respect to Palabos, except for a few exceptions, to allow researchers to use it along with future versions of Palabos. Currently LBfoam uses Palabos v2.0, which is the latest version.

The algorithms folder contains the PLIC, ray-tracing, Poisson disk-sampling algorithm, and other related functions. The *dynamics* folder contains the classes for advection-diffusion coupling and applying the Henry's law boundary condition. The *bubble* folder includes the classes for calculating gas diffusion

<img src="images/5-6.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 4.** Effect of $\varPi$ on bubble coalescence. The leftmost image shows the initial condition at $t = 0$ while the rest results are at $t = 1700$.

<img src="images/5-7.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 5.** Effect of $d_{max}$ on the lamella thickness. Results are at t = 1700. In all the simulations $k_\eta = 0.032$. Simulation parameters are similar to the run in Fig. 4

<img src="images/6-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 6.** Bubbles ascending due to the effect of gravity. Left: Initial configuration of bubbles. Middle: Bubbles ascend due to buoyancy. Right: The disjoining pressure field shown for a selected portion of the middle image shown with the red box. $k_{II} = 0.02$ and $d_{max} = 4\delta_l$.

<img src="images/6-4.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 7.** Given a nucleation probability field, a disk sampling algorithm distributes the bubbles subject to a minimum distance (left). Bubbles can be distributed in an organized fashion (right).

into each bubble, updating bubble pressures, tracking bubble coalescence, calculation of disjoining pressure, and updating bubbles gas content. The *models* folder includes a 2D FSLBM model which is not available in Palabos. The directory *examples/lbfoam* includes a variety of demo cases. With the ongoing development of the library, this directory structure may change in the future.

*lbfoam2D.h* and *lbfoam3D.h* header files provide access to LB-foam classes for 2D and 3D simulations, respectively. Each LBfoam function/class must be called using the namespace called `lbfoam` (e.g. `lbfoam::PLIC2D`).

Palabos uses a data-structure called “multi-block” that is composed of a number of Cartesian meshes, that combined create a computational domain. These cartesian meshes are distributed to a number of processing units. At each iteration, every processor tags the cells on its sub-domain that belong to a bubble with a unique ID using a flood-fill algorithm, and attaches bubble information such as volume and gas content to the ID. The ID of each bubble is unique and global among processors. In the case of foaming, there are two situations that require special communication (data transfer) between processors. The first relates to the calculation of the disjoining pressure: when a bubble interface is closer than $d_{max}$ from a sub-domain boundary, an adjacent bubble could be in another sub-domain. In this case, the communication envelope between the two processors must be expanded as much as $d_{max}$. Second, when a bubble occupies multiple sub-domains, bubble gas content must be shared among all sub-domain processors. Since gas can diffuse into a bubble

from different sub-domains, this communication is necessary to calculate the correct value of gas content at each iteration. Bubble merging or splitting is carefully monitored at each iteration as the gas content must be distributed to the resulting bubble(s) in proportion to their volume(s).

While bubble tracking involves multiple communications between distributed CPUs, we evaluated the performance of our model on up to 100 nodes (with 40 processors each) on the SciNet Niagara supercomputer [53] at the University of Toronto, and were able to achieve close to linear parallel scaling.

## **4. Validation and sample results**

### **4.1. Advection-diffusion**

We begin by examining the solution of the advection–diffusion equation to an available analytical solution. The schematic of the problem is shown in Fig. 9. A 1D section of liquid (in red) of length $L$ moves at a constant velocity ($v_x$) within a rectangular domain, and is surrounded by gas on both sides. Boundaries are periodic, and gas is generated at a constant rate within the liquid ($q$ is the source term), and diffuses into the gas phase across the interfaces. The steady-state analytical solution for the concentration $c$ is given by

$$
\frac{8D(c - k_H p_g)}{q L^2} = 1 - x' \tag{32}
$$

where $x' = 2x/L$.

<img src="images/7-0.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 8.** LBfoam directory structure

<img src="images/7-1.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 9.** Schematic of the advection-diffusion problem

|                |       |
| :------------: | :---: |
| $v_x$          | 0.2   |
| $q$            | $1e^{-6}$ |
| $\nu$          | 0.25  |
| $D$            | 0.06  |
| Domain size    | $200 \times 20$ |
| $k_H$          | 0.01  |
| $p_g$          | $\frac{1}{3}$ |
| $L$            | 40    |

<img src="images/7-7.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 10.** A comparison between an LBfoam result and an analytical steady-state result for the system shown in Fig. 9.

The simulation parameters are given in Table 1. Fig. 10 shows that the simulation result matches the analytical solution, demonstrating that the advection–diffusion equation is being correctly solved, and that Henry’s law on the moving interface boundaries is being properly applied.

<img src="images/7-10.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 11.** Numerical convergence based on the L2-norm of the error ($E$). The slope shows an order of convergence of 2.

We confirmed this result using other parameter sets, and conducted grid independence and order of convergence tests based on acoustic scaling using domain sizes with $0.5\times$, $2\times$, and $4\times$ the resolution of the domain size presented here. As shown in Fig. 11, the L2-norm of the error ($E$) converges with an order of accuracy of 2.

<img src="images/8-3.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 12.** Initial configuration of a 3D LBM simulation of single bubble growth
The domain consists of $100 \times 100 \times 100$ cells.

<img src="images/8-13.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 13.** Comparison of LBfoam results and an analytical bubble growth model for the growth of a single bubble in a large reservoir. Square, circular, and triangular markers correspond to LBfoam results for $\Delta c = 0.1, 0.3$ and $0.5$, respectively.

### **4.2. 3D bubble growth**

The following is the analytical solution to the 1D “Cell Model” for a single bubble growing in an infinite reservoir (i.e. the gas concentration at infinity $c_\infty$ is constant [54]):

$$
R(t) = \sqrt{2\Delta c V_m D t + R_0^2} \tag{33}
$$

$R(t)$ is bubble radius at time $t$, $R_0$ is the initial bubble radius, $V_m = RT/p$ is the molar volume and $\Delta c = c_\infty - c_R$ where $c_R = k_H p_g$.

To solve the same problem in LBfoam, a bubble nucleus is placed in a reservoir 30 times larger than the initial radius of the bubble, so that for the duration of the simulation $c_\infty$ remains almost constant (see Fig. 12). In the simulation, $R_0 = 3\delta_l$, $k_H = 0.001$, $D = 0.03$, $V_m = 3$, $p_0 = 1/3$, $\rho = 1$, $\gamma = g = 0$, and $\nu = 0.25$, and we varied $c_\infty$ so that $\Delta c = 0.1, 0.3$ and $0.5$. The radius of bubble was calculated as $R = \sqrt[3]{3V_b/4\pi}$ where $V_b$ is the bubble volume (although the bubble remained almost spherical throughout the simulations). The comparison between Eq. (33) and LBfoam is given in Fig. 13 and shows very good agreement. The small discrepancy between the results can be attributed to the assumption that $c_\infty$ remains constant throughout the simulation, and the related effect of the domain boundaries on the growth of the bubble.

### **4.3. Bubble dissolution**

In foam injection molding (FIM), bubbles nucleate due to a pressure drop at the inlet gate during filling. Due to large shear stresses during the mold-filling process, these gate-nucleated bubbles become undesirably elongated [55]. To promote foam uniformity in high-pressure FIM, these bubbles are re-dissolved into the polymer by increasing the cavity pressure to promote the solubility of the gas, where the gas diffuses from the bubbles back into the polymer melt. Uniform bubbles are then nucleated again by a second pressure drop (due to melt shrinkage or mold opening) [56].

LBfoam can be used to study bubble dissolution. In Fig. 14, a bubble is placed in the middle of a liquid with no initial gas

content, and with the source term set to zero. The non-zero concentration of gas at the bubble-liquid interface results in the diffusion of gas from the bubble to the liquid, until the bubble is fully dissolved.

### 4.4. *Foaming*

In the following, we parameterize simulations based on lattice units. The conversion between lattice units and SI units is straightforward and can be done by defining a length scale and a reference density for the simulation. Examples of unit conversions for foaming simulations are given in [23,24]. The system parameters for each simulation are given in the figure captions.

2D foams have been investigated in fields such as rheology, microfluidics and many others (e.g. [57–60]). LBfoam is capable of simulating 2D foams as shown in Fig. 15, in a rectangular container initially containing 300 nuclei. The simulation domain consists of $450 \times 650$ cells. Initially a portion of the domain is filled with the liquid medium, gravity $g = 0$ and, the nuclei are randomly distributed, each with a radius of 3 cells. The initial gas concentration $c_0$ is zero; instead, the gas is generated by a constant source term (all the simulation parameters are given in the figure caption). Note that some of the bubbles coalesce with other bubbles during the simulation.

Under the influence of gravity the behavior is different, as liquid gradually moves to the bottom of the container, leaving the top of the foam dry of liquid. This effect is known as foam drainage, and has been extensively studied for Newtonian and non-Newtonian fluids (e.g. [61–66]), previous foam drainage studies have been largely experimental; little mathematical and numerical modeling has been done. As shown in Fig. 16, foam drainage can be observed in the simulation results, in the presence of gravity. The liquid accumulates at the bottom of the container. It can also be seen that after drainage large sections of the foam evolve into honeycomb structures forming dry and wet foam sections (see Fig. 16) similar to experimental observations [67]. The natural emergence of foam drainage illustrates the capability of the model for foam drainage studies of complex foaming phenomena.

An example of a 3D simulation is given in Fig. 17. 40 bubble nuclei are randomly distributed in a liquid medium, each with an initial radius of 3 cells. The domain is made up of $300 \times 200 \times 200$ cells, or 12 million in total.

<img src="images/9-0.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 14.** Dissolution of a bubble in a liquid with no initial gas content. The concentration gradient around the bubble at $t = 0$ is due to the Henry's law boundary condition at the liquid-bubble interface. Note that the final free surface height is lower at $t = 5000$ compared to $t = 0$ due to the conservation of mass of the liquid. **Parameters:** $\tau = 0.98$, $\tau_\sigma = 0.8$, $RT = 500$, $c_0 = 0$, $k_H = 0$, $\rho = 1$, $k_H = 5 \times 10^{-3}$, $g = 0$, $\gamma = 4.2 \times 10^{-3}$.

<img src="images/9-1.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 15.** 2D foaming *Parameters:* $\tau = 0.9$, $\tau_g = 0.6$, $RT = 1$, $c_0 = 0.0$, $k_\Pi = 8 \times 10^{-3}$, $\rho = 1$, $k_H = 10^{-3}$, $g = 0$, $\gamma = 5 \times 10^{-3}$, $q = 5 \times 10^{-5}$ *num. nuclei* = 300.

<img src="images/9-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 16.** The influence of gravity on foam drainage. In both simulations $t = 30000$. **Left:** *Parameters:* $\tau = 0.95$, $\tau_g = 0.53$, $RT = 50$, $c_0 = 0.02$, $k_H = 32 \times 10^{-3}$, $q = 0$, $\rho = 1$, $k_H = 10^{-5}$, $g = 0$, $\gamma = 5 \times 10^{-3}$, *num. bubbles* $= 150$, *distribution*: *uniform*. **Middle:** *Parameters:* Same as (a) except $g = 3 \times 10^{-5}$. **Right:** Foam drainage experimental result courtesy of European Space Agency.

<img src="images/10-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 17.** 3D simulation of foaming with 40 randomly distributed nuclei in a domain of $300 \times 200 \times 200$ cells. The time steps from top left to bottom right are 0, 5000, 10000, and 30000, respectively. *Parameters:* $\tau = 0.95$, $\tau_g = 0.53$, $RT = 5$, $c_0 = 0.018$, $k_H = 2 \times 10^{-2}$, $q = 0$, $\rho = 1$, $k_H = 10^{-5}$, $g = 0$, $\gamma = 5 \times 10^{-3}$. *num. bubbles* = 40.

<img src="images/10-5.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 18.** A 3D LBfoam result (right) resembles the foam structure in an aluminum foam (image from Wikimedia/Creative Commons).

In Fig. 18 we illustrate a comparison between a cross-section of the 3D simulation result and an aluminum foam, that shows good qualitative agreement. However, a qualitative comparison is not yet possible, as accurate experimental results of a foaming process with many bubbles that clearly describe all of the initial conditions are scarce in the literature. In the future, we expect to further verify the model experimentally using an in-situ foaming visualization tool [55].

### 4.5. *The effect of nuclei distribution*

The initial nuclei distribution can affect the foam structure. Fig. 19 demonstrates three cases (A, B and C): in A the bubbles are initially distributed close to the middle of the liquid, in C they are distributed evenly, and in B bubbles are distributed somewhere between A and C. A non-uniform distribution can occur for various reasons; for example, the liquid center is hotter and promotes nucleation. As shown in Fig. 19, the different initial distributions result in different foam structure and expansion. Where the bubbles are distributed more uniformly, the foam expands further, the average size of the bubbles is larger, and bubbles are more homogeneous (see Fig. 20). This is because when bubbles are nucleated only in the middle of the liquid, the outer bubbles have access to more liquid than the bubbles near the middle, and so grow larger while bubbles near the center remain small.

This result demonstrates how the software can be used to perform parametric studies on foaming processes that may lead to practical insights. For example, as shown above, a heterogeneous distribution of bubbles will lead to less expansion of the foam, and large bubbles may introduce structural imperfections.

## **5. Conclusion**

We have developed a simulation software based on the lattice Boltzmann Method that can simulate foaming in 2D and 3D. An advection–diffusion equation is coupled to a fluid flow solver to account for dissolved gas diffusion into bubbles, subject to a Henry's law boundary condition at bubble-liquid interfaces. A volume-of-fluid method is used to track and locate bubble interfaces. The model accounts for disjoining pressure between bubbles, surface tension, film drainage, and bubble dynamics, including bubble growth, deformation, coalescence, bursting and splitting. To incorporate the disjoining pressure into the model, a fast traversal algorithm is used to calculate the distance between adjacent bubbles, and the bubble interfaces are reconstructed via a PLIC algorithm. The library is based on the Palabos library, which enables large scale parallel simulations. Simulation results demonstrate the potential of the model to provide a better understanding of the evolution, structure, and rheology of foams.

The software is publicly available under the AGPL v3 license at the following Github repository, and is being continuously improved:
https://github.com/mehdiataei/LBfoam

## **Declaration of competing interest**

The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

## **Acknowledgments**

We thank the Natural Sciences and Engineering Research Council of Canada (NSERC) and Autodesk Inc., Canada for their financial support. Computations were performed on the Niagara supercomputer at the SciNet HPC Consortium. SciNet is funded by: the Canada Foundation for Innovation; the Government of Ontario, Canada; Ontario Research Fund — Research Excellence, Canada; and the University of Toronto, Canada.

<img src="images/11-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 19.** Effect of initial bubble nuclei distribution on the foam structure. Bottom: $t = 0$, top: $t = 10000$ Parameters: $400 \times 450$ domain, $\tau = 0.9$, $\tau_g = 0.6$, $RT = 1$. $c_0 = 0$, $k_{II} = 0.032$, $\rho = 1$, $k_H = 10^{-5}$, $g = 0$, $\gamma = 5 \times 10^{-3}$.

<img src="images/11-3.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. 20.** Average and standard deviation of bubble diameters for the simulations presented in Fig. 19.

## **Appendix A. Ray tracing traversal algorithm**

The ray tracing algorithm for detection of adjacent bubbles is as follows:

For each interface cell, the algorithm marches along the interface normal $\vec{n}$ away from the bubble, until it finds an interface that belongs to another bubble. Referencing the traversal algorithm in 2D described in Algorithm 1, for an interface cell $i$, the line along the negative direction of the interface normal is defined as:
$$
\underline{n} = -\vec{n} = \beta \begin{bmatrix} -n_x \\ -n_y \end{bmatrix} \quad \beta \geq 0
$$
where $n_x$ and $n_y$ are the components of the normal vector. First, the algorithm calculates the values of $\beta$ required for $\underline{n}$ to cross the vertical (*betaMaxX*) and horizontal (*betaMaxY*) cell boundaries of cell $i$ (*betaMaxX*). The first neighboring cell along $\underline{n}$ is determined by the minimum of *betaMaxX* and *betaMaxY*. In order to locate the subsequent neighboring cells along $\underline{n}$, the minimum of *betaMaxX* and *betaMaxY* is found after incrementing by the value of $\beta$ required to move along $\underline{n}$ for one cell length.

Extending the algorithm to 3D is trivial and only requires calculating $betaMaxZ$ in the $z$ direction to calculate the minimum of $betaMaxX$, $betaMaxY$ and $betaMaxZ$.

$$
\begin{align}
\hline 
&\textbf{Algorithm 1: Traversal algorithm} \\[5pt] 
\hline \\[-10pt] 
1 &\quad d_{max}\text{: maximum marching distance} \\ 
2 &\quad nx, ny\text{: outward normal components} \\ 
3 &\quad x, y\text{: cell coordinates} \\ 
4 &\quad I\text{: set of interface cells} \\ 
5 &\quad BC\text{: set of boundary cells} \\ 
6 &\quad ID\text{: bubble IDs} \\[5pt] 
7 &\quad \textbf{foreach } (nx, ny) \in I \textbf{ do} \\ 
8 &\qquad // \text{The value of } \beta \text{ required to exit the initial vertical and horizontal cell boundaries.} \\ 
9 &\qquad betaMaxX \leftarrow abs(0.5/nx); \\ 
10 &\qquad betaMaxY \leftarrow abs(0.5/ny); \\ 
11 &\qquad // \text{The value of } \beta \text{ required to move the length of one vertical and horizontal cell boundary.} \\ 
12 &\qquad betaDeltaX \leftarrow 2 * betaMaxX; \\ 
13 &\qquad betaDeltaY \leftarrow 2 * betaMaxY; \\ 
14 &\qquad // \text{stepX and stepY Determine direction of the marching algorithm.} \\ 
15 &\qquad stepX \leftarrow nx >= 0.0 \ ? \ 1 : -1; \\ 
16 &\qquad stepY \leftarrow ny >= 0.0 \ ? \ 1 : -1; \\ 
17 &\qquad // \text{nextX and nextY are initialized with the starting cell coordinates.} \\ 
18 &\qquad nextX \leftarrow x; \\ 
19 &\qquad nextY \leftarrow y; \\ 
20 &\quad \textbf{for } i \leftarrow 1 \textbf{ to } d_{max} \textbf{ do} \\ 
21 &\qquad \textbf{if } betaMaxX < betaMaxY \textbf{ then} \\ 
22 &\qquad\quad betaMaxX \ += \ betaDeltaX; \\ 
23 &\qquad\quad nextX \ += \ stepX; \\ 
24 &\qquad \textbf{else if } betaMaxX == betaMaxY \textbf{ then} \\ 
25 &\qquad\quad betaMaxX \ += \ betaDeltaX; \\ 
26 &\qquad\quad betaMaxY \ += \ betaDeltaY; \\ 
27 &\qquad\quad nextX \ += \ stepX; \\ 
28 &\qquad\quad nextY \ += \ stepY; \\ 
29 &\qquad \textbf{else} \\ 
30 &\qquad\quad betaMaxY \ += \ betaDeltaY; \\ 
31 &\qquad\quad nextY \ += \ stepY; \\ 
32 &\qquad \textbf{if } ID(nx, ny) == ID(nextX, nextY) \textbf{ then} \\ 
33 &\qquad\quad \textbf{continue}; \\ 
34 &\qquad \textbf{if } (nextX, nextY) \in BC \textbf{ then} \\ 
35 &\qquad\quad \textbf{break}; \\ 
36 &\qquad \textbf{if } (nextX, nextY) \in I \textbf{ then} \\ 
37 &\qquad\quad \textbf{return } (nextX, nextY); \\[5pt] 
\hline
\end{align}
$$

<img src="images/12-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

**Fig. B.21.** Effect of $d_{max}$ on a foaming process. Results are at t = 7200. Parameters: $\tau = 0.9$, $\tau_g = 0.6$, $RT = 1$, $c_0 = 0.0$, $k_\Pi = 32 \times 10^{-3}$, $\rho = 1$, $k_H = 10^{-5}$, $g = 0$, $\gamma = 5 \times 10^{-3}$, $q = 5 \times 10^{-5}$ *num. nuclei* = 244.

## **Appendix B. Effect of $d_{max}$ on foam structure**

**Fig. B.21** shows that a larger $d_{\max}$ ($d_{\max} = 6\delta_l$ vs. $4\delta_l$) results in flatter and thicker lamellae, which can prohibit bubble coalescence.

## **References**

[1] M. Sangeetha, S. Prakash, K.S. Sridharraja, J. Muralimano, Int. J. Ambient Energy (2020) 1–9.
[2] Hermann F. Seibert, Reinf. Plast. 50 (1) (2006) 44–48.
[3] J. Smardzewski, I. Grbac, S. Prekrat, in: I. Grbac (Ed.), Nonlinear Elastic of Hyper Elastic Furniture Foams, Faculty of Forestry, University of Zagreb, Zagreb, Croatia, 2007, pp. 77–84.
[4] Composites A 100 (2017) 71–80.
[5] C. Wang, V. Shaayegan, M. Ataei, F. Costa, S. Han, M. Bussmann, C.B. Park, Eur. Polym. J. 119 (2019) 189–199.
[6] Francisco García-Moreno, Mater. (Basel, Switzerland) 9 (2) (2016) 85.
[7] Y. Du, A.B. Li, X.X. Zhang, Z.B. Tan, R.Z. Su, F. Pu, L. Geng, Mater. Lett. 148 (2015) 79–81.
[8] R.D. Patel, Chem. Eng. Sci. 35 (11) (1980) 2352–2356.
[9] M. Amon, C. Denson, Polym. Eng. Sci. 24 (13) (1984) 1026–1034.
[10] A. Arefmanesh, S.G. Advani, E.E. Michaelides, Polym. Eng. Sci. 30 (20) (1990) 1330–1337.
[11] A. Arefmanesh, S.G. Advani, Rheol. Acta 30 (1991) 274.
[12] A. Arefmanesh, S.G. Advani, Polym. Eng. Sci. 35 (3) (1995) 252–260.
[13] R. Elshereef, J. Vlachopoulos, A. Elkamel, Eng. Comput. 27 (3) (2010) 387–408.
[14] S.L. Everitt, O.G. Harlen, H.J. Wilson, J. Non-Newton. Fluid Mech. 137 (1–3) (2006) 46–59.
[15] S.L. Everitt, O.G. Harlen, H.J. Wilson, J. Non-Newton. Fluid Mech. 137 (1) (2006) 60–71.
[16] P. Yue, J.J. Feng, C.A. Bertelo, H.H. Hu, J. Comput. Phys. 226 (2) (2007) 2229–2249.
[17] S. Chen, G.D. Doolen, Annu. Rev. Fluid Mech. 30 (1) (1998) 329–364.
[18] M. Barzegari, H. Bayani, S.M.H. Mirbagheri, H. Shetabivash, J. Mater. Res. Technol. 8 (1) (2019) 1258–1266.
[19] M. Karimi, H. Droghetti, D.L. Marchisio, Comput. Phys. Comm. 217 (2017) 138–148.
[20] S. Geier, M. Piesche, J. Comput. Multiph. Flows 6 (4) (2014) 377–390.
[21] N. Thürey, R. Keiser, M. Pauly, U. Rüde, Graph. Models 71 (6) (2009) 221–228, 2006 ACM SIGGRAPH/Eurographics Symposium on Computer Animation (SCA 2006).
[22] N. Thürey, U. Rüde, Adv. Eng. Mater. 12, 247–263.
[23] C. Körner, M. Thies, R.F. Singer, Adv. Energy Mater. 4 (10) (2002) 765–769.
[24] C. Körner, M. Thies, T. Hofmann, N. Thürey, U. Rüde, J. Stat. Phys. 121 (1) (2005) 179–196.
[25] S. Donath, C. Feichtinger, T. Pohl, J. Götz, U. Rüde, in: H. Sips, D. Epema, H. Lin (Eds.), Euro-Par 2009 Parallel Processing, 2009, pp. 735–746.
[26] R. Ammer, M. Markl, U. Ljungblad, C. Körner, U. Rüde, Comput. Math. Appl. 67 (2) (2014) 318–330.

[27] D. Anderl, S. Bogner, C. Rauh, U. Rude, A. Delgado, Comput. Math. Appl. 67 (2) (2014) 331–339.
[28] Y. Nishi, P.V. Doan, Comput. & Fluids 88 (2013) 108–114.
[29] S. Donath, K. Mecke, S. Rabha, V. Buwa, U. Rüde, Comput. & Fluids 45 (1) (2011) 177–186.
[30] P.V. Coveney, S. Succi, Irina Ginzburg, Konrad Steiner, Phil. Trans. R. Soc. A 360 (1792) (2002) 453–466.
[31] J. Latt, O. Malaspinas, D. Kontaxakis, A. Parmigiani, D. Lagrava, F. Brogi, M.B. Belgacem, Y. Thorimbert, S. Leclaire, S. Li, F. Marson, J. Lemus, C. Kotsalos, R. Conradin, C. Coreixas, R. Petkantchin, F. Raynaud, J. Beny, B. Chopard, Comput. Math. Appl. (2020).
[32] Z. Guo, B. Shi, N. Wang, J. Comput. Phys. 165 (1) (2000) 288–306.
[33] X. He, L. Luo, J. Stat. Phys. 88 (3) (1997) 927–944.
[34] E. Ezzatneshan, Math. Comput. Simulation (ISSN: 0378-4754) 156 (2019) 158–177, http://dx.doi.org/10.1016/j.matcom.2018.07.013.
[35] X. He, Q. Zou, L. Luo, M. Dembo, J. Stat. Phys. 87 (1) (1997) 115–136.
[36] Guo-Qing Chen, A-Man Zhang, Xiao Huang, Theor. Appl. Mech. Lett. 8 (4) (2018) 252–256.
[37] Daniele Chiappini, Phil. Trans. R. Soc. A 378 (2175) (2020) 20190407.
[38] Yann Thorimbert, Jonas Lätt, Bastien Chopard, J. Comput. Sci. 33 (2019) 1–10.
[39] Zhang Chuanhu, Chen Songgui, Sun Qicheng, Jin Feng, Acta Geol. Sin. - Engl. Ed. 90 (3) (2016) 999–1010.
[40] H. Amirshaghaghi, M.H. Rahimian, H. Safari, Int. Commun. Heat Mass Transfer 75 (2016) 282–294.
[41] S.J. Cummins, M.M. Francois, D.B. Kothe, Comput. Struct. 83 (6) (2005) 425–434.
[42] S. Afkhami, M. Bussmann, Internat. J. Numer. Methods Fluids 57 (4) (2008) 453–472, http://dx.doi.org/10.1002/fld.1651.
[43] J. Boyd, J.M. Buick, S. Green, Phys. Fluids 19 (9) (2007) 093103.
[44] T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva, E.M. Viggen, The Lattice Boltzmann Method, Springer, Cham, 2017.
[45] Michael Thies, Lattice Boltzmann modeling with free surfaces applied to formation of metal foams, 2005.
[46] Pengtao Yue, James J. Feng, Chun Liu, Jie Shen, J. Non-Newton. Fluid Mech. (ISSN: 0377-0257) 129 (3) (2005) 163–176.
[47] C. Huber, Y. Su, C.T. Nguyen, A. Parmigiani, H.M. Gonnermann, J. Dufek, J. Geophys. Res.: Solid Earth 119 (1) (2014) 216–239.
[48] J. Amanatides, A. Woo, A Fast Voxel Traversal Algorithm for Ray Tracing, Dept. of Computer Science, University of Toronto, 1984.
[49] C. Koerner, Integral Foam Molding of Light Metals: Technology, Foam Physics and Foam Simulation, Springer, 2008.
[50] R. Scardovelli, S. Zaleski, J. Comput. Phys. 164 (1) (2000) 228–237.
[51] J. López, J. Hernández, P. Gómez, F. Faura, Comput. Phys. Comm. 223 (2018) 45–54.
[52] R. Bridson, Fast Poisson disk sampling in arbitrary dimensions, 2007.
[53] M. Ponce, R. Zon, S. Northrup, D. Gruner, J. Chen, F. Ertinaz, A. Fedoseev, L. Groer, F. Mao, B.C. Mundim, M. Nolte, J. Pinto, M. Saldarriaga, V. Slavnic, E. Spence, C. Yu, W.R. Peltier, Proceedings of the Practice and Experience in Advanced Research Computing on Rise of the Machines (Learning), in: PEARC '19, Association for Computing Machinery, New York, NY, USA, 2019.
[54] L.E. Scriven, Chem. Eng. Sci. (ISSN: 0009-2509) 10 (1) (1959) 1–13.

[55] Vahid Shaayegan, Guilong Wang, Chul B. Park, Eur. Polym. J. 76 (2016) 2–13.
[56] M. Tromm, V. Shaayegan, C. Wang, H. Heim, C.B. Park, Polymer 160 (2019) 43–52.
[57] J. Marchalot, J. Lambert, I. Cantat, P. Tabeling, M.-C. Jullien, EPL (Europhys. Lett.) 83 (6) (2008) 64006.
[58] Antoine Béruet, Isabelle Cantat, Soft Matter 15 (2019) 1562–1570.
[59] D. Weaire, R. Höhler, S. Hutzler, Adv. Colloid Interface Sci. 247 (2017) 491–495.
[60] J. Winkelmann, F.F. Dunne, V.J. Langlois, M.E. Möbius, D. Weaire, S. Hutzler, Colloids Surf. A 534 (2017) 52–57.

[61] M.D. Morey, N.S. Deshpande, M. Barigou, J. Colloid Interface Sci. 219 (1) (1999) 90–98.

[62] A. Saint-Jalmes, Soft Matter 2 (2006) 836–849.

[63] M. Safouane, A. Saint-Jalmes, V. Bergeron, D. Langevin, Eur. Phys. J. E 19 (2) (2006) 195–202.

[64] P. Stevenson, Chem. Eng. Sci. 61 (14) (2006) 4503–4510.

[65] O. Arjmandi-Tash, A. Trybala, F.M. Mahdi, N.M. Kovalchuk, V. Starov, Colloids Surf. A 521 (2017) 112–120.

[66] A. Anazadehsayed, N. Rezaee, J. Naser, J. Colloid Interface Sci. 511 (2018) 440–446.

[67] N.D. Denkov, K.G. Marinova, Colloid. Part. Liq. Interfaces (2006) 383–444.
