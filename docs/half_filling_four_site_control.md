# Four-site strong-coupling control — fixed test design

This is a local 36-dimensional half-filled theory fixture, not a continuation of the eight-donor interaction scan. It checks explicit finite-\(U\) inequalities in a regime that satisfies the analytical norm condition, without fitting an asymptotic exponent or looking for a pair branch.

Use \(L=4\), source populations \((2,2)\), and final populations \((3,3)\), \((1,1)\). The five independent actual hopping entries in units \(t=1\) are \(h_{01}=1,\ h_{12}=3/4,\ h_{20}=i/2,\ h_{23}=5/8,\ h_{30}=-3/8\), with Hermitian reverse entries, zero diagonal and all other entries zero. The three fixed dimensionless interactions are \(U/t=32,64,128\). Check both channels using all four local onsite probes and an equal mixture over the complete source ground multiplet.

Use the ordered ranks of the full final \(X=1\) atomic group, with no energy window. Check \(2J_c/U<1\) independently in every sector with the Hermitian maximum absolute row sum \(J_c\) of the kinetic matrix; the group is then isolated over the entire straight hopping path by Weyl. Save the exact rank and the sufficient gap bound along that path. Compare the spectral residue with the explicit projector bound, the total weight with both the projector upper bound and the variational lower bound, and the complete total with the doublon/empty-site availability sum rule. Save raw measurements and allowances, not eigenvectors. This is a numerical test of the inequalities on one fixed graph, not a proof of the power laws.

Replay: `python3 -B checks/half_filling_four_site_control.py --out <fresh-json>`.
