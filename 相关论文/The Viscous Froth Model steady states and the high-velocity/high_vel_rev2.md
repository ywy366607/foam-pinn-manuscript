# **The Viscous Froth Model: steady states and the high-velocity limit**

**BY S.J. COX $^1$, D. WEAIRE $^2$, G. MISHURIS $^1$**

$^1$ *Institute of Mathematics and Physics, Aberystwyth University, Aberystwyth SY23 3BZ, UK*

$^2$ *School of Physics, Trinity College, Dublin 2, Ireland*

The steady-state solutions of the Viscous Froth Model for foam dynamics are analyzed, and shown to be of finite extent or to asymptote to straight lines. In the high-velocity limit the solutions consist of straight lines with isolated points of infinite curvature. This analysis is helpful in the interpretation of observations of anomalous features of mobile two-dimensional foams in channels. Further physical effects need to be adduced in order to fully account for these.

**Keywords:** foams, discrete microfluidics, interface motion

## **1. Introduction**

Foams are widely used in traditional applications such as fire-fighting and froth flotation [1, 2]. More recently they have begun to find new applications in the emerging field of discrete microfluidics [3, 4], in which small volumes of gas (or, equivalently, liquid) can be manipulated within narrow channels.

When monodisperse bubbles are confined in narrow channels with a low liquid fraction, they generally form ordered structures [3, 5] – see figure 1. They may be readily manipulated in networks of such channels. Such a system is suggestive of a practical system of microfluidics [6], so the motion of the bubbles, when driven by a pressure, is of practical as well as basic interest. The desire to predict the structure and dynamics of such of a foam arises from the requirement to design both chemical formulation and container geometry with maximum efficiency, to perform specific functions.

In a rectangular channel whose width is much greater than its depth, the structure in question may be regarded as essentially two-dimensional. That is, each bubble touches both of the bounding plates and the soap films that span the gap are perpendicular to those plates. Accordingly a 2D model, previously developed in the physics of foams [7] has been used in this area. This “viscous froth” model is only a provisional or skeletal one (including in particular linear relationships when power laws may be more realistic), but it has succeeded in shedding light on some observed phenomena that are seen when the flow velocity is large enough to depart from the quasistatic condition [7, 8, 9, 10]. However, it then appeared that significant qualitative details of observed structures were apparently not compatible with the model and it was not clear what needed to be added to it. The present study, which explores the high velocity limit, was stimulated in part by these anomalous structures.

We review the model in §2 and find its steady-state solutions for single lines in §3. Even this apparently straightforward problem presents quite a wealth of mathematical detail. Simplicity is restored in the high velocity limit [10], which is described in §4. Any of these steady-state solutions may be used to provide pieces of a more general solution in which the lines meet at $120^\circ$, allowing comparison with experiment, as discussed in §5.

## **2. The viscous froth model**

A static dry foam can be represented by the ideal 2D soap froth [11], in which each film is a circular arc, and three arcs meet at a vertex at equal angles of $120^\circ$. The elastic force on each film, which is the product of curvature $\kappa$ and surface (or line) tension $\gamma$, balances the pressure difference $\Delta p$ across it according to the Laplace law, $\Delta p = \gamma\kappa$. The Viscous Froth Model (VFM) extends the ideal soap froth to predict the dynamics of such structures at finite deformation rate. See figure 2. In the VFM *three* forces act on each element and sum to zero, since inertia is neglected. They are due to surface tension, pressure difference and a drag force which resists motion normal to the film.

Consider a point on a soap film: a force balance in the direction of the normal leads to the following evolution equation:

$$
\Delta p - \gamma\kappa = \lambda v_n^\beta \tag{2.1}
$$

<img src="images/2-1.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 1. A 211 (or staircase or hex-2) structure in static equilibrium.

<img src="images/2-9.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 2. Factors determining the local balance of forces in the static case and in the VFM. In the VFM, a viscous drag force is included. The pressure difference is $\Delta p = p_2 - p_1$

where $\lambda$ is the drag coefficient and $v_n$ the normal velocity. The exponent $\beta$ is usually set to unity (the linear VFM, as considered here) to speed up the numerical algorithm and to simplify analytical theory [7].

Note that the $120^{\circ}$ rule for internal vertex angles is an essential feature of the model, since three equal surface tension forces, and no others, act on a point.

## **3. Steady-state motion**

This analysis is concerned with steady-state motion with constant velocity. It generalizes earlier treatments of steady-state solutions of curvature-driven growth (the VFM with zero pressure difference), reviewed in [12], and soap film motion in channels [9]. Here we state the key results, relegating derivations and details to the Appendix.

We look for solutions of the VFM for motion at a constant velocity of magnitude $V$. We use Cartesian axes and seek curves that translate in the positive $x$-direction by writing eq. (2.1) in the following form [13]:

$$
\Delta p + \gamma \frac{x_{yy}}{(1+x_y^2)^{3/2}} = \frac{\lambda V}{(1+x_y^2)^{1/2}}, \tag{3.1}
$$

where $x_y$ is the derivative of $x$, etc. We normalize the $x$ and $y$ coordinates by the length-scale

$$
L_0 = \frac{\gamma}{V\lambda} \tag{3.2}
$$

and write

$$
\alpha = \frac{\Delta p}{\lambda V} \tag{3.3}
$$

(cf. the mobility parameter $a$ of [10, eq. (18)]) to give

$$
\alpha + \frac{x_{yy}}{(1+x_y^2)^{3/2}} = \frac{1}{(1+x_y^2)^{1/2}}. \tag{3.4}
$$

There are three classes of solutions, the details of which are given in the Appendix. Note that, given the form of (3.1), we may choose each curve to originate at $(0,0)$. They are classified according to their shape at the origin,

<img src="images/3-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 3. Examples of steady-state solutions of the VFM for uniform translation in the $x$ direction at velocity $V$. These consist of either straight lines, curves that asymptote to straight lines or curves of finite extent, and have (a) linear ($\alpha = 0.5$), (b) square-root ($\alpha = -0.5$ (short dashes), $0.5$ (solid line), $1.5$ (long dashes)) or (c) quadratic ($\alpha = -1.5$ (dotted line), $-0.5$ (short dashes), $0.5$ (solid line), $1.5$ (long dashes)) behaviour at the origin respectively. The parameter $\alpha$, defined by (3.3), represents the ratio of driving pressure to the drag. For more detail see figure 4.

illustrated schematically in figure 3; for given $\alpha$ there may be more than one solution, distinguished by the tangent at the origin.
The most straightforward steady states are simply straight lines (in which the middle term of eq. (3.4) is zero) with slope
$$
\frac{\mathrm{d} y}{\mathrm{~d} x}= \pm\left|\alpha^{-2}-1\right|^{-1 / 2},
\tag{3.5}
$$
as in figure 3(a). These solutions are found only for $|\alpha| \leq 1$; for $\alpha=0$ (i.e. no pressure difference) they are parallel to the $x-$axis while for $\alpha=\pm 1$ they are parallel to the $y-$axis.
In addition there are curves that evolve from the origin with $y \sim \pm \sqrt{x}$, as $x \rightarrow 0$. For $0<\alpha \leq 1$ they asymptote to the above straight lines (eq. (3.5)). Otherwise they reach a region of zero slope at which we terminate our calculation to leave curves of finite extent with accessible endpoints - see figure 4(a). The details of the envelopes, which are the locus of the endpoints, are presented in the Appendix.
Finally, there are solutions with $y \sim \pm x^2$ at the origin, shown in figure 4(b). For positive $\alpha$ these lie above the $x$-axis, and changing the sign of $\alpha$ results in a reflection in this axis. For $|\alpha| \leq 1$ they again asymptote to the above straight lines (eq. (3.5)). As for the previous case, we follow the curves up to the point at which the respective derivatives tend to infinity, and the corresponding points lie on essentially the same envelope.
The coincidence of the envelopes can be seen by appealing to figure 3: each curve of finite extent in figure 3(b), with square-root behaviour at the origin, approaches the envelope as a parabola. Thus it is also represented in figure 3(c), i.e. it is one of the curves with quadratic behaviour at the origin, albeit with a shift and possible change of orientation. For example, the dashed curve for $\alpha=-0.5$ in the quadrant $x>0, y>0$ in figure 3(b) can be translated to its (dashed) equivalent in the quadrant $x<0, y<0$ in figure 3(c).
Each curve of finite extent can also be extended with any other solution for the same value of $\alpha$. For example, the curve for $\alpha=1.5$ in the quadrant $x>0, y>0$ in figure 3(c) can be continued by the curve for $\alpha=1.5$ in the quadrant $x<0, y>0$ in figure 3(b). This is elaborated upon below, in figure 5.
As the velocity increases, the extent of the finite, curved, solutions tends to zero, while the straight line solutions remain invariant. The other solutions of infinite extent tend toward piece-wise straight-line forms, as discussed below.
Before proceeding, we first illustrate the use of the steady state solutions with the example of a single bubble confined within a channel and attached to a moving side wall, shown in figure 5. The ends of the interface enclosing the bubble are fixed to the wall at $y=0$ a distance $2 L$ apart, and the wall is moved in the positive $x$ direction with speed $V$. We use a Surface Evolver-based implementation [8, 14] to solve the VFM to find the bubble shape, with parameters $\gamma=\lambda=1, L=1 / \sqrt{2}$, time step $\Delta t=1 \times 10^{-5}$ and *circa* 60 line segments. The pressure $p$ in the bubble is varied to enforce a constraint of fixed area, $A_b = \pi L^2/2$, although for the values of $V$ considered here $p$ never differs greatly from $\gamma/L$. Figure 5(a) shows bubble shapes for different $V$, which cease to be physical when $V$

<img src="images/4-0.png" style="zoom:70%; display: block; margin: 0 auto;" />

##

Figure 4. Detailed results for steady-state solutions of the VFM for uniform translation with velocity $V$ in the $x$ direction and given pressure difference $\Delta p$, completing the sketch of figure 3. (a) Square-root behaviour at the origin: $\alpha = \Delta p / (\lambda V)$ increases from -2 to 2 in steps of 0.25. Mullins' solution (the "grim reaper") for grain-growth (i.e. the VFM without pressure differences) [15] corresponds to the case $\alpha = 0$, while the case $\alpha = 1$ is a vertical line. A second numerical calculation gives the shape of the limiting boundary (envelope). The solutions are completed by reflecting in the line $y = 0$ and, in the case of solutions of infinite extent ($\alpha \in [0, 1]$, shown with thicker lines) taking the asymptotic slope. (b) Quadratic behaviour at the origin: $\alpha$ increases from 0 (the $x$-axis) to 2 in steps of 0.25. Solutions for negative $\alpha$ can be found by reflecting in the line $y = 0$. Solutions of semi-infinite extent, for $\alpha \in [0, 1]$, are shown with thicker lines. Each curve (or part thereof) of finite extent can be obtained from (a) by reflection and translation, and the limiting boundary is a reflection of the one in (a). The solutions may be normalized according to (3.2).

is sufficiently large that the angle between the trailing edge and the wall goes to zero. We find this critical velocity to be $V \approx 2.3$ (figure 5(b)): the angles at the leading and trailing edges are equal only at low velocity, and as the velocity increases, the angle at trailing edge decreases more quickly.

We show in figure 5(c) how the solutions of figure 4 can be used to predict the bubble shape. In the case $V = \gamma/L = \sqrt{2}$, the parameter $\alpha$ is equal to one. Thus the shape of the leading edge is given by part of the curve for $\alpha = 1$ in figure 4(b). Since the pressure difference acts in the opposite direction on the trailing edge, the latter's shape is given by part of the curve for $\alpha = -1$ in figure 4(a). The two are joined at the point where the slope is vertical, and truncated to give two endpoints the required distance apart. The simulation result is clearly consistent with the derived steady-state solutions (figure 5(c)).

### **4. High velocity limit**

Here we examine more carefully the forms that emerge as $V$ tends to infinity, by reference to figures 3 and 4. It is easiest to consider $\alpha$ to be constant which, in an experiment, would imply that $\Delta p$ is increased in proportion to $V$, according to (3.3), (i.e. fixing $\alpha$ whilst varying the pressure difference [9]) while $\lambda$ is kept constant. This analysis builds upon the results of Grassia et al. [10], who showed that the curvature is pushed towards the side walls and gave approximate expressions for the film shape there.

The only effect of increasing $V$ to a high value is then to uniformly shrink the curves progressively wherever they have finite curvature. The normalized infinite (or semi-infinite) solutions have significant curvature only close to the origin. The curvature here is of order $1/r \approx \alpha/L_0 (= \Delta p/\gamma)$, and the curvature is concentrated within a distance of the origin that is of order $r$. Now consider the evolution of the curve as the velocity goes to infinity. The curved parts become ever sharper, as $r$ goes to zero.

In the limit $V \to \infty$, the solutions therefore consist entirely of straight lines. Consider, for example, the solution that we have referred to as “square-root, $\alpha = 0.5$” in figure 3(b). In this case, the limiting high-velocity solution consists of a pair of straight lines inclined at $\pm 30^\circ$ to the $x$-axis and joined at the origin, where the curvature is infinite. The case that is referred to as “quadratic, $\alpha = 0.5$” in figure 3(c) consists of just a single line, also inclined at $30^\circ$. All other solutions or parts of solutions vanish in the limit $V \to \infty$, so we are left with essentially a single possibility consisting of straight lines, arising from the three cases of figure 3.

### (a) *Applying the high-velocity solutions*

In appropriate cases, we would hope to use these simple solutions directly. Note that we may cut any piece of the infinite curves of figure 3 to fit certain boundary conditions. We may also use such pieces to construct high-velocity solutions with vertices, for structures such as the one of figure 1.

The main subtlety in doing so relates to the infinite curvature at the kink of the solution in figures 3(b) and (c). If a solution is excised that has this as an endpoint, the tangent at the rear end of this curve is not well-defined. By reference to figures 3 and 4, we see that the direction of the tangent may be taken to lie anywhere in a broad range of angles.

To demonstrate these results, we first perform representative VFM calculations on a single film.

### (b) *Single film with moving endpoints*

Consider a single film (or line) which experiences a pressure difference $\Delta p$ and whose endpoints, located a distance $2L$ apart in the $y$ direction, move at constant velocity $V$ in the $x$-direction. We solve the VFM numerically, as described above, to determine the steady-state shape of the film in this case, for fixed $\alpha$ and $\gamma = \lambda = L = 1$. Figure 6(a) shows the convergence towards the predicted shape as the velocity (and pressure difference) increases for $\alpha = 0.5$. In the special case $\alpha = 0$, the films consist of segments of Mullins' solution.

### (c) *Single film between parallel walls*

Now consider a single film which experiences a pressure difference $\Delta p$ that pushes it along a straight channel of width 2. In addition to the drag on the bounding plates, with drag coefficient $\lambda$, we introduce a further drag on the side walls of the channel proportional to velocity, with coefficient $\lambda_{sw}$. There is then a new evolution equation for the points of the film at the side walls:

$$
\lambda_{sw} v = \gamma \cos \theta \tag{4.1}
$$

<img src="images/6-2.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 5. The shape of a bubble attached to a moving side wall. (a) Shapes for different velocities $V$, with the endpoints a distance $2L = \sqrt{2}$ apart. $V$ increases from 0 to 2 in steps of 0.5. (b) The angle between the film and the wall for different velocities. (c) Comparison between the shape found in a numerical simulation of the VFM and the curves of figure 4 in the case $V = 1.43$.

where $\theta$ is the angle between the film and the wall.

The numerical implementation of the VFM described above is used to find the shape and velocity of the film for given pressure difference $\Delta p$ and drag coefficient $\lambda_{sw} = 0.01$. For these parameter values we find that the velocity increases in direct proportion to $\Delta p$, giving $\alpha \approx 1$. Figure 6(b) shows the convergence with increasing velocity towards

<img src="images/7-1.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 6. (a) Examples of numerical solutions for the steady-state shape of a single film between two endpoints which move to the right with velocity $V$. The applied pressure difference is chosen to give, in this case, $\alpha = 0.5$. For the highest velocity shown ($V = 100$), the curve consists essentially of a pair of inclined lines joined by a short arc, as predicted. Note then the difficulty in defining the included angle at $y = 0$. (b) Examples of numerical solutions for the steady-state shape of a single film within a channel with side wall drag and an imposed pressure gradient $\Delta p$, following [10]. As $\Delta p$ increases, the steady velocity of the film increases in proportion, so that the film converges to the predicted shape for $\alpha = 1$ consisting of a straight line with curvature concentrated at the wall.

the film shape expected from figure 4 for this value of $\alpha$. That is, the film becomes vertical away from the wall and the angle $\theta$ decreases to zero.

## (d) *Staircase structure*

We next consider the extended array of bubbles depicted in figure 1; in order to mimic experiments [3] we choose to find the steady-state shape of this 211 or staircase structure at finite flow-rate, with sidewall drag as in (4.1).

To avoid end-effects, we use a sample that is periodic in the $x$-direction, in a channel of width $2L = 7/4$ with bubble area $7\sqrt{3}/4$. A pressure gradient is applied by invoking an additional contribution of $\Delta p^*$ to the pressure difference across each film. (This results in a drop of $2\Delta p^*$ between adjacent bubbles on the same side of the channel.) For sufficiently high $\Delta p^*$, the angle $\theta$ goes to zero and the system becomes unstable. In what follows we shall concentrate on the configuration close to this unstable limit, denoting the critical values of pressure and velocity by $\Delta p_{\text{crit}}^*$ and $V_{\text{crit}}$ respectively.

Applying the arguments of the previous sections leads us to expect the limiting structure at high velocity to take a surprising form: it returns to the original static or low-velocity form of figure 1. This is consistent with what we find (figure 7): note that curvature is here concentrated at the points of contact with the side walls, so that a contact angle consistent with the drag at the side walls is maintained.

There is an apparent approximate scaling for the critical velocity and pressure difference in the high velocity limit:

$$
V_{\text{crit}} \approx 0.1 \frac{\gamma}{\lambda_{sw}}, \quad \Delta p_{\text{crit}}^* \approx 0.05\gamma \left( \frac{\lambda}{\lambda_{sw}} \right), \tag{4.2}
$$

which, with the exception of the pre-factors, can be derived from (2.1) and (4.1) in the limit in which $\theta \to 0$. This scaling for $V_{\text{crit}}$ is in agreement with the results in [10] for a single film (cf. §4.c).

## **5. Discussion**

We are therefore able to distinguish two important cases: the case $|\alpha| \le 1$ consists of solutions that asymptote to a straight-line solution, while for $|\alpha| > 1$ they do not. In the former case, we find the “inverted wing” and the “hockey

<img src="images/8-5.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 7. (a) The critical velocity and twice the pressure difference of the 211 structure as functions of the ratio of drag coefficients $\lambda/\lambda_{sw}$. The ratio $2\Delta p^*_{\text{crit}}/V_{\text{crit}} = 2\alpha$ tends to one as the velocity tends to infinity. The 211 structure at steady-state with $\lambda_{sw} = 0.002$ and (b) $\Delta p^*_{\text{crit}} = 11.0$ and (c) $\Delta p^*_{\text{crit}} = 50.0$, each superimposed on the static structure of figure 1 shown in grey. It is clear that the structure is returning to the low-velocity form in the limit of high velocity, which is consistent with the arguments given here: those films separating bubbles on opposite sides of the channel have a slope of $\pm 30^\circ$ (as predicted by (3.5) with $\alpha = 0.5$) while those separating neighbouring bubbles on the same side of the channel, which experience a pressure difference of $2\Delta p^*$, become vertical (the case $\alpha = 1$ in figure 4).

stick" shown in figure 3. In the latter, all solutions are of finite extent. For any given system, with fixed drag coefficient $\lambda$, $V$ increases with $\Delta p$ (not necessarily in proportion) so that $\alpha$ does not vary much [10]. If $\alpha$ is sufficiently small in magnitude, then as $V$ or $\Delta p$ tends to infinity any curved region shrinks as its curvature too becomes infinite.

The analysis of the previous sections has proved useful in understanding the way in which the results of numerical simulations vary with $V$. But can they, in the end, shed light on the existing experimental results which provoked this study? These we show in figure 8; they may be summarized as follows:

*   the lines are almost straight.
*   internal vertex angles clearly deviate from $120^\circ$.

The first result is entirely consistent with the kind of high-velocity solutions that we have described. At first sight, it might seem that the existence of undefined tangents at endpoints is the source of the anomalous internal angles, but a careful application of the rules that follow from §4 shows this to be impossible. That is, deviations from the $120^\circ$ angle rule *cannot* be explained by the present model. We may ask what *additional* effects might be responsible for them. Although we have no definite evidence as yet, a prime candidate is the effect of a drag force acting at the vertex,

<img src="images/9-3.png" style="zoom:70%; display: block; margin: 0 auto;" />

Figure 8. Snapshot of an experiment in which a 211 structure is propelled rapidly to the right along a rectangular channel (width $w \approx 5\text{mm}$, depth $h \approx 1\text{mm}$) by an imposed pressure [3]. A dry foam in steady plug flow is observed, that is, all elements of the structure move with the same velocity $V$ of the order of centimetres per second.

which is in reality a junction of finite extent. One may envisage a vertex correction in the form of a force acting at the vertex point. Such forces have been posited before, but without any experimental support.

If such a connection is considered, we find that the angles observed in figure 8 (notwithstanding the difficulty of measuring such an angle from an image of a foam) are such that the required vertex force must act in the direction of the velocity, rather than opposing it. This *negative drag* on a vertex seems unphysical at first. However, it may be taken to represent the *change* in the local drag as a *finite vertex* (attached to a finite transverse Plateau border) is replaced by the point vertex of the present model. There is no reason why the finite vertex should not suffer a lesser drag force. Further experiments are required to test this suggestion and interpretation.

Experiments on single films in micro-channels [16, 17] show similar shapes to those found in figure 6(a), and further analysis of those experiments may be useful in trying to observe the curvature of the films close to the wall. In addition, the solutions derived here may be combined in different ways to shed light on, for example, the motion of single bubbles in channels.

The present appreciation of the properties of the model is a step forward in modelling microfluidic networks, but we would not wish to underestimate the further factors that may come into play in due course, particularly when shearing states are considered. They include at least film stretching (Marangoni etc.) effects, finite Plateau borders, flow in Plateau borders, surface viscosity and nonlinear drag laws. For example, the VFM as originally formulated included a power-law form for the velocity, in order to accommodate the Bretherton-type analysis of bubble motion in tubes [18], and Grassia et al. [10] find that for $\beta < 1$ there is an increase in the width of the region in which the curvature is concentrated at steady-state. Nevertheless the present model provides an adequate platform to begin to investigate designs of networks and their components, for experimental testing.

We thank W. Drenckhan for stimulating discussion and the provision of experimental results. Financial support from (DW) the European Space Agency (MAP AO-99-108: C14914/02/NL/SH, MAP AO-99-075: C14308/00/NL/SH), (GSM) the Wales Institute of Mathematical and Computational Sciences, and (SJC) EPSRC (EP/D048397/1, EP/D071127/1) is gratefully acknowledged.

## **References**

[1] A.M. Kraynik. *Foam flows*. **Ann. Rev. Fluid Mech.**, 20:325–357, 1988.

[2] R.K. Prud’homme & S.A. Khan, editors. *Foams: Theory, Measurements and Applications*, volume 57 of *Surfactant Science Series*. Marcel Dekker, New York, 1996.

[3] W. Drenckhan, S.J. Cox, G. Delaney, H. Holste, & D. Weaire. Rheology of ordered foams – on the way to Discrete Microfluidics. *Coll. Surf. A*, 263:52–64, 2005.

[4] P. Garstecki, I. Gitlin, W. DiLuzio, G.M. Whitesides, E. Kumacheva, & H.A. Stone. Formation of monodisperse bubbles in a microfluidic flow-focusing device. *Appl. Phys. Lett.*, 85:2649–2651, 2004.

[5] P. Garstecki & G.M. Whitesides. Flowing Crystals: Nonequilibrium Structure of Foam. *Phys. Rev. Lett.*, 97:024503, 2006.

[6] D. Weaire & W. Drenckhan. Structure and dynamics of confined foams: A review of recent progress. *Adv. Coll. Interf. Surf.*, 137:20–26, 2007.

[7] N. Kern, D. Weaire, A. Martin, S. Hutzler, & S.J. Cox. Two-dimensional viscous froth model for foam dynamics. *Phys. Rev. E*, 70:041411, 2004.

[8] S.J. Cox. A Viscous Froth Model for Dry Foams in the Surface Evolver. *Coll. Surf. A*, **263**:81–89, 2005.

[9] T.E. Green, A. Bramley, L. Lue, & P. Grassia. Viscous Froth Lens. *Phys. Rev. E*, **74**:051403, 2006.

[10] P. Grassia, G. Montes-Atenas, L. Lue, T.E. Green, A foam film propagating in a confined geometry: Analysis via the viscous froth model. *Eur. Phys. J. E*, **25** (2008), 39–49.

[11] D. Weaire & S. Hutzler. *The Physics of Foams*. Clarendon Press, Oxford, 1999.

[12] D. Weaire & S. McMurry. Some Fundamentals of Grain Growth. *Solid State Physics*, **50**:1–36, 1996.

[13] S.J. Cox & G. Mishuris. Remarks on the accuracy of algorithms for motion by mean curvature in bounded domains. *Preprint*, **arXiv:0803.3719**, 2008.

[14] K. Brakke. The Surface Evolver. *Exp. Math.*, **1**:141–165, 1992.

[15] W.W. Mullins. Two-Dimensional Motion of Idealized Grain Boundaries. *J. Appl. Phys.*, **27**:900–904, 1956.

[16] C. Raufaste. *Rhéologie et imagerie des écoulements 2D de mousse. Approche expérimentale, numérique et théorique*. PhD thesis, Université Joseph Fourier - Grenoble I, 2007.

[17] J.-P. Raven. *Generation, flow and manipulation of a microfoam*. PhD thesis, Université Joseph Fourier - Grenoble I, 2007.

[18] F.P. Bretherton. The motion of long bubbles in tubes. *J. Fluid Mech.*, **10**:166–188, 1961.

[19] J.A. Glazier & D. Weaire. The kinetics of cellular patterns. *J. Phys: Condens. Matter*, **4**:1867–1894, 1992.

[20] K. Brakke. *The motion of a surface by its mean curvature*. Princeton University Press, Princeton, NJ, 1977.

### **Appendix A. Derivation of steady-state solutions**

It is apparent that the VFM is closely related to motion by local curvature [19]. Indeed, it was designed to be so in the limit in which pressure differences between cells go to zero. Motion by mean curvature [20, 12], also known as the curve-shortening problem and described by the eikonal-curvature equation, is often invoked to describe the motion of grain boundaries in crystals. Mullins [15] gave steady-state solutions in this limit (i.e. eq. (2.1) with $\Delta p$ set to zero) for translation, rotation and expansion. Here, we generalize the solutions for translation to the case of the VFM.

We classify the solutions of (3.4) with respect to their behaviour at origin (since we can set $x(0) = 0$ without loss of generality). We conclude that
$$
x(y) = a y^\varpi + O(y^{\varpi+\epsilon}), \quad y \to 0+,
$$
where the following three cases can be distinguished:
$$
\begin{align}
\varpi &= 2, & a &= \frac{1-\alpha}{2}, & -\infty < \alpha < \infty, \\
\varpi &= 1, & a &= \pm \frac{\sqrt{1-\alpha^2}}{\alpha}, & -1 \leq \alpha \leq 1, \\
\varpi &= 1/2, & a &= \sqrt{\frac{2}{\alpha}}, & \alpha > 0.
\end{align}
\tag{A 1}
$$
There are in fact no other cases. A further condition on the derivative at the origin is required to distinguish the different branches of the solution.

Solutions in the case $\varpi = 1$ are straight-lines given by (3.5), found only for $|\alpha| \leq 1$.

(a) Case $\varpi = 2$

To seek further, curved, steady-state solutions, we rewrite (3.1) with the substitution: $\tan \zeta = x_y$:
$$
y = \int \frac{\cos \zeta}{\cos \zeta - \alpha} \mathrm{d}\zeta. \tag{A 2}
$$
In the case $\varpi = 2$ we adopt the following boundary conditions:
$$
x(0) = 0, \quad x_y(0) = 0. \tag{A 3}
$$
Depending on the value of the parameter $\alpha$ three different families of solutions with finite gradient are possible (see figure 4(a)): finite length solutions for $\alpha < 0$ and $\alpha > 1$ and infinite length solutions for $0 \le \alpha \le 1$ that tend to the respective straight-line solutions discussed above. Note that the limiting cases are the well-known Mullins solution ($\alpha = 0$) or a line parallel to the $y$ axis when $\alpha = 1$.

This behaviour, as well as the shape of the envelope, can be confirmed by an analysis of the corresponding differential equation (A 2). Under the conditions (A 3), this takes the form
$$
y = G(\tan^{-1}(x_y)), \quad G(t) = \int_0^t \frac{\cos \zeta}{\cos \zeta - \alpha} \mathrm{d}\zeta \tag{A 4}
$$
with argument restricted to the interval $(0, \cos^{-1}(\alpha))$. $G(t)$ itself takes the following form [9], depending on the value of $\alpha$:
$$
G(t) = \begin{cases} 
t + \frac{2\alpha}{\sqrt{\alpha^2-1}} \tan^{-1}\left(\sqrt{\frac{\alpha+1}{\alpha-1}} \tan\left(\frac{t}{2}\right)\right) & |\alpha| > 1, \\
t - \frac{\alpha}{\sqrt{1-\alpha^2}} \log\left|\frac{1-\beta\tan(t/2)}{1+\beta\tan(t/2)}\right| & |\alpha| < 1,
\end{cases} \tag{A 5}
$$
where $\beta = \sqrt{(1+\alpha)/(1-\alpha)}$. For any $\alpha < 0$, $G(t)$ is a positive increasing and bounded function in the interval $[0, \pi/2]$. Then the solution to (3.4) under the conditions (A 3) takes the form:
$$
x(y) = \int_0^y \tan(G^{-1}(t)) dt, \quad 0 \le y \le y_*(\alpha) = G(\pi/2), \tag{A 6}
$$
where $G^{-1}$ is the inverse to the function $G$. In the case $\alpha > 1$, the function $G(t)$ decreases in the interval $[0, \pi/2]$, and the solution takes the same form (A 6) but now $x(y) < 0$ for $y > 0$. In both of these cases the curves are of finite extent and we can compute their envelope, consisting of the points $(y_*, x(y_*))$, from (A 6). On the other hand, it follows from (A 4) that $x_y(y) \to \infty$ as $y \to y_*$ for any fixed $\alpha < 0$ or $\alpha > 1$. As the point $(y_*, x(y_*))$ can be always shifted to the origin of a new coordinate system, this means that the end of any curve for a given value of $\alpha$ (satisfying conditions (A 3)) can be continued by another curve from the remaining class of solutions, which satisfy slightly different conditions (A 7), described below. Note that the solutions obtained can be extended to negative $y$, as $x \in C^2[0, y_*]$. In fact, due to the symmetry in (3.4), $x(-y) = x(y)$.

(b) Case $\varpi = 1/2$

The third case of (A 1), $\varpi = 1/2$, cannot satisfy the conditions (A 3) since $x_y(y)$ is in the interval $(\cos^{-1}(\alpha), \pi/2]$ (cf. (A 2) and (A 4)). This solution has infinite derivative at the origin, and we therefore apply the conditions
$$
y(0) = 0, \quad y_x(0) = 0. \tag{A 7}
$$
The corresponding equation for the derivative $y_x$ can be evaluated in a similar way to (3.4), to give:
$$
\alpha - \frac{y_{xx}}{(1+y_x^2)^{3/2}} = \frac{y_x}{(1+y_x^2)^{1/2}}. \tag{A 8}
$$
Note that the case $\alpha = 0$ gives the trivial solution $y(x) \equiv 0$ and is excluded from the following analysis. The solutions to (A 8) are invariant with respect to changing the signs of both $y$ and $\alpha$ together; thus solutions for negative $\alpha$ may be found by reflecting those for the corresponding positive value of $\alpha$ in the $x$ axis.

We now have $\tan \zeta = y_x$ and hence
$$
x = - \int_0^{\tan^{-1}(y_x)} \frac{\cos \zeta}{\sin \zeta - \alpha} \mathrm{d}\zeta = - \log \frac{|\sin(\tan^{-1} y_x) - \alpha|}{|\alpha|}. \tag{A 9}
$$
This can be re-written in the form
$$
y_x(x) = \frac{\alpha(1 - e^{-x})}{\sqrt{|1 - \alpha^2(1 - e^{-x})^2|}}, \tag{A 10}
$$
with the following solution for $|\alpha| < 1$ and $x$ such that $|e^{-x} - 1| < |\alpha|^{-1}$:
$$
y(x) = \sin^{-1}\left(\alpha(e^{-x} - 1)\right) + \frac{\alpha}{\sqrt{1 - \alpha^2}} \log \left| \frac{1 + \alpha^2(e^{-x} - 1) + \sqrt{1 - \alpha^2}\sqrt{1 - \alpha^2(e^{-x} - 1)^2}}{e^{-x}(1 + \sqrt{1 - \alpha^2})} \right|. \tag{A 11}
$$
Then, from (A 10), the following asymptotic formula holds for any $|\alpha| \le 1$:
$$
\lim_{x \to +\infty} y_x = \frac{\alpha}{\sqrt{|1 - \alpha^2|}}, \tag{A 12}
$$
That is, as $x \to \infty$ all curves again asymptote to straight lines, with the same slope as before (eq. (3.5)).

## (c) *Envelope*

Finally, we note that the non-zero points where the gradient $y_x$ is zero ($\varpi = 2$) or infinite ($\varpi = 1/2$) coincide, since they both correspond to a limit of integration in (A 2), but from different sides (i.e. one can either integrate from the point at which $y_x = 0$ to the point at which $y_x \to \infty$, or alternatively from $y_x \to \infty$ to $y_x = 0$). Thus, we can give an expression for the envelope. In parametric form, for the case $\varpi = 1/2$ (figure 4(b)), it is

$$
\begin{align}
y_*(x_*) &= \frac{\pi}{2} - \frac{\alpha}{2\sqrt{1-\alpha^2}} \log \left| \frac{1+\sqrt{1-\alpha^2}}{1-\sqrt{1-\alpha^2}} \right|, & x_* &= \log \frac{\alpha}{1+\alpha}, & 0 < \alpha < 1, \\
y_*(x_*) &= \frac{\pi}{2} - \frac{\alpha}{2\sqrt{\alpha^2-1}} \left( \frac{\pi}{2} - \sin^{-1} \frac{1}{\alpha} \right), & x_* &= \log \frac{\alpha}{1+\alpha} < 0, & \alpha > 1, \\
y_*(x_*) &= -\frac{\pi}{2} + \frac{\alpha}{2\sqrt{\alpha^2-1}} \left( \pi + 2\tan^{-1} \frac{1}{\sqrt{\alpha^2-1}} \right), & x_* &= \log \frac{\alpha}{\alpha-1} > 0, & \alpha > 1.
\end{align}
\tag{A 13}
$$

For negative $\alpha$ one needs to change the sign of $y_*$. It is possible to eliminate the parameter $\alpha$ to have explicit representations in cartesian coordinates, but we deliberately stay with the parametric form since it shows clearly the value of the physical parameter $\alpha$ for every point on the curve.
