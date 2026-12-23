# The algebraic Novikov spectral sequence by integer matrices

Everything at the prime 2. Degrees are half the topological ones: |v_i| = |t_i| = 2^i - 1.
A = BP_* = Z_(2)[v_1, v_2, ...] with the Hazewinkel generators, Γ = BP_*BP = A[t_1, t_2, ...], I = (2, v_1, v_2, ...),
P = Γ/I = F_2[t_1, t_2, ...].

## 1. The ring of the logarithm

Let L = Z_(2)[ℓ_1, ℓ_2, ...], the ℓ_i the coefficients of the logarithm (ℓ_0 = 1). Hazewinkel's relation is
2ℓ_n = Σ_{0≤i<n} ℓ_i v_{n-i}^{2^i}. Put q_i = v_i/2. Then

    ℓ_n = q_n + Σ_{0<i<n} 2^{2^i - 1} ℓ_i q_{n-i}^{2^i},

so L = Z_(2)[q_1, q_2, ...], and ℓ_n ≡ q_n mod 2.

**Lemma 1.** I^k = A ∩ 2^k L. *Proof.* c v^J = c 2^{|J|} q^J, where |J| is the number of factors. A sum Σ c_J v^J lies in 2^k L
iff val(c_J) + |J| ≥ k for all J, iff it lies in I^k. ∎

(The logarithm and the Hazewinkel generators are standard: Ravenel, *Complex cobordism*, Appendix A2.)

So computing in A modulo I^R is computing with integers modulo 2^R.

**Lemma 2.** With η_R(ℓ_n) = Σ_{0≤i≤n} ℓ_i t_{n-i}^{2^i} (t_0 = 1), the map L ⊗ L → L[t_1, t_2, ...], a ⊗ b ↦ a η_R(b), is an
isomorphism. *Proof.* t_n = η_R(ℓ_n) - ℓ_n - Σ_{0<i<n} ℓ_i t_{n-i}^{2^i}, by induction. ∎

Under it Γ sits in the trivial Hopf algebroid L ⊗ L. This is why no coproduct of BP_*BP is ever computed.

## 2. Resolutions

That a minimal resolution over P lifts to one over Γ, and that its primitives with the I-adic filtration compute the algebraic Novikov
spectral sequence, is due to Wang (*Computations of the Adams-Novikov E_2-term*, Chinese Ann. Math. Ser. B 42 (2021)); he lifts by
Gaussian elimination over A. Lifting arbitrarily and then removing the error in d d by successive
corrections along a filtration, each a lifting problem over the associated graded algebra, is Nassau's proposal for the C-motivic Steenrod
algebra (arXiv:1910.04063, section 7), with the Bockstein filtration; here the filtration is by powers of I.

A map of cofree comodules D: Γ⊗X → Γ⊗Y is the same as a left A-linear map δ: Γ⊗X → A⊗Y, a table of δ(t^E x) in A.
The primitives of Γ⊗X are the η_R(a)x, a in A, and D is on them

    d(a x) = δ(η_R(a) x),   d: A⊗X → A⊗Y additive, extended to L⊗X → L⊗Y.

By Lemma 2, D(a η_R(b) x) = a·(the primitive of d(bx)). Hence D is determined by d, D'D is given by the matrix product d'd, and
D'D = 0 iff d'd = 0. The change between the tables δ(t^E x) and d(ℓ^E x) = δ(η_R(ℓ)^E x) is a triangular substitution (Lemma 2).

*The lift.* Let D_1, ..., D_{s-1} be a resolution over Γ whose reduction mod I is the minimal resolution of F_2 over P, and let x be a
generator of X_s. Choose δ_x lifting its differential mod I. Suppose e = δ_x D_{s-1}: Γ⊗X_{s-2} → A has values in I^k. Modulo
I^{k+1} it is an F_2-linear map P⊗X_{s-2} → I^k/I^{k+1}, i.e. one functional e_J on P⊗X_{s-2} for each monomial of degree k in
v_0 = 2, v_1, v_2, .... We have e D_{s-2} = 0, so each e_J is a cycle of the dual complex, which is exact (for s = 2 use e(1) = 0);
hence e_J = y_J D_{s-1} mod I. Changing δ_x by a y = Σ y_J v^J with values in I^k changes e modulo I^{k+1} by y D_{s-1} mod I,
because y is left linear and only D_{s-1} mod I matters. So subtract y and continue with k + 1. This proves that the lift exists
(I-adic limit) and is the algorithm: **each step is a solve over the resolution mod I, separately for each monomial v^J**.
Any two lifts are isomorphic as filtered complexes, so the spectral sequence does not depend on the choices.

In the program: the table of e modulo 2^R; the bit 2^k of e is Σ e_J q^J (ℓ ≡ q mod 2). That only J with |J| ≤ k occur is the
statement that e has values in A, and is asserted.

## 3. The spectral sequence

Filter A⊗X_s by I^k. The algebraic Novikov spectral sequence of this complex has E_1 = F_2[v_0, v_1, ...]⊗X_s and
E_2 = Ext_P(F_2, I^k/I^{k+1}). By Gheorghe-Wang-Xu it is the C-motivic Adams spectral sequence of the cofibre of τ (cited, not proved
here). Gradings: a class in cohomological degree s, internal degree t (halved), filtration k has

    stem n = 2t - s,   Adams filtration f = s + k,   weight w = t,   d_r: (n, f, w) → (n - 1, f + r, w).

d_r raises k by r - 1. Examples: h_1 = (1,1,1) with s = t = 1, k = 0; h_0 = (0,1,0) with s = t = 0, k = 1.

*Precision.* 2^k z in I^k gives d(2^k z) = 2^k d(z), so d modulo 2^R on L⊗X gives d: I^k → I^k/I^{k+R} for every k. **Hence R bits determine
E_2 and all d_r with r ≤ R, and say nothing about longer ones.** Coefficients are kept modulo 2^16 (or 2^32, 2^64) and are right modulo 2^R.
Longer differentials are excluded by degrees or by a larger R (`scripts/check_long.py` lists the tridegrees where one is possible).
The torsion of the groups does not matter; the range of powers of 2 needed is only the length of the differentials.

*Computation.* In the basis q^J x a row is d(v^J x)/2^{|J|}. The coefficient of q^K in it is divisible by 2^{|K| - |J|} (d preserves A
and I^k; asserted). A pair e = v^J x, f = v^K y with |J| = |K| and odd coefficient is cancelled by a filtered change of basis; this
removes the part of d_1 that is F_2[v_0]-free. On the rest, for k from large to small, the elements 2^{k-|J|} v^J x with |J| ≤ k are
reduced by leading terms (Curtis): if 2^k-source and leading term of filtration k + r - 1 are paired, there is a d_r. For k ≥ t the
pattern is periodic in k and acyclic for t > 0, so finitely many k suffice.

## 4. Range

For stems ≤ N and s ≤ S all t ≤ (N+S)/2 are needed. The classes with s > about (n+8)/5 lie on h_1-towers; there the answer is known
(Andrews-Miller: h_1^{-1} of the E_2-term of Adams-Novikov is F_2[α_1^{±1}, α_3, α_4]/(α_4^2)).

## 5. What the program asserts

d d = 0 modulo I^R in every degree; each error lies in I^k and has coefficients in A; each error class is a cycle that bounds; d preserves
A and the filtration. Tests: associativity of the product of P*, the two base changes q ↔ ℓ are inverse. These assertions together
fail for a wrong η_R or coproduct: the resolution mod I uses the coproduct t_n ↦ Σ t_i ⊗ t_{n-i}^{2^i}, the lift only η_R.

## 6. Names and products

*E_2 as one filtered complex.* Put v_0 = 1. An element of E_1 = F_2[v_0, v_1, ...]⊗X_s in degree t with the power k of I becomes an element of
V_s = F_2[q_1, q_2, ...]⊗X_s, and k gives v_0 back. So E_1 in (s, t, k) is F_k V_s, spanned by the q^J x with |J| ≤ k; d_1 is one map d: V_s → V_{s+1}
that preserves F; multiplication by h_0 = v_0 is the inclusion F_k ⊂ F_{k+1}. Hence E_2 in (s, t, k) is H^s(F_k V), and the persistence reduction of d
(basis ordered by |J|, reduce each d(e) by the earlier ones with the same last term) gives all k at once: each reduced d(e) with last term f is
a cocycle z_f that exists from k = |f| on and is a boundary from k = |e| on. **E_2 is the direct sum of the h_0-towers {v_0^a z_f : 0 ≤ a < |e| - |f|}**
and of F_2[v_0] in s = t = 0. (V is acyclic in degrees t > 0, so every cocycle there is a sum of z_f; asserted.)

*The coaction.* d is the map dual to C_{s+1} → C_s of the resolution mod I: d(q^J x) = Σ (coefficient of t^F in the coaction of q^J) y over the
terms (F, x) of the differential of y. On I^k/I^{k+1} the coaction is v_n ↦ Σ_{0≤i≤n} v_i ⊗ t_{n-i}^{2^i}, multiplicative.

*Products.* h_n in Ext_P^1(F_2, F_2), n ≥ 1, is the generator of X_1 of degree 2^{n-1}. Lift it to a chain map φ: C_{s+1} → C_s of the resolution mod I
(each step one solve). Then z ↦ z∘φ, computed by the same formula as d, is multiplication by h_n on H(F_k V) = Ext_P(F_2, I^k/I^{k+1}). The lift φ is
unique up to homotopy, so the product of classes does not depend on it. Any other class of Ext_P(F_2, F_2) can be treated in the same way; the
program does h_1, h_2, ... only.

*Differentials.* Through the cancellations of section 3 and the Curtis reduction the program keeps the part of each source that has the least power of I;
what is subtracted with a higher power of I does not change it. This part and the one of the target are cocycles in F_k V and F_{k+r-1} V and are written in
the towers. For each (s, t, k) the sources of all d_r together with the elements on which all d_r vanish (listed with r = 0) span E_2.

*What is canonical.* The groups, the products and the differentials as maps. **Not canonical**: the basis of X_s where several generators have the same degree;
the choice of z_f among the classes with the same products (another order of the monomials gives other last terms); a source of d_r up to classes
with longer differentials, and a target up to targets of shorter ones. A name v^J[s-i] is therefore an address in this resolution, not
an invariant: it means the class of the cocycle listed for it. What carries over to other tables is the position in the products and differentials.

## 7. The maps from and to the sphere

The cofibre sequence of τ gives 0 → coker τ → E_2 → ker τ → 0 with Ext over C on both sides, linear over all h_i. `scripts/sphere_map.py` determines both
maps ι and π from this and from the tables of products alone:

1. The image of an element that is not a product is an unknown vector over F_2; images of products follow. Each relation Σ h_i y_i = 0 gives linear equations.
2. ι(1) = 1; ι is injective and π surjective in each degree. If few unknowns are left in a degree, all assignments are tried and the linear equations common to
   the possible ones are added.
3. ι comes from the map S → Cτ, so d_2 maps the image of ι to itself. This is used where the image in the target degree is known.
4. π ι = 0, used where the image of ι is known.

Every equation is a consequence of theorems, so the true maps are among the solutions, provided the tables are right. **The equations determine the maps only in part**: classes with the same products cannot be
told apart, and the choice then runs along the whole h_1-tower. The output lists the possible images; nothing is guessed. The chain map of section 8 gives
the images themselves.

## 8. The chain map from the resolution over the motivic Steenrod algebra

Let A be the C-motivic Steenrod algebra modulo τ. Its dual is P[ξ_1, ξ_2, ...]⊗E[τ_0, τ_1, ...], and P = F_2[ξ_i] is the coalgebra of the previous sections, the t_n
being the conjugates of the ξ_n. The program `cmot` of the sseq fork computes a resolution of F_2[τ] over the motivic Steenrod algebra; **modulo τ it is a minimal free resolution R of
F_2 over A** (the terms without operations all have a factor τ). So its generators are a basis dual to E_2 of Cτ.

*The target.* Let K be the dual of the Koszul complex E[τ_i]⊗F_2[v_i], d τ_i = v_i, with the coaction τ_n ↦ τ_n⊗1 + Σ ξ_{n-i}^{2^i}⊗τ_i, v_n ↦ Σ ξ_{n-i}^{2^i}⊗v_i, and
C the minimal resolution over P. A acts on C through P. **D = C⊗K with the diagonal action is a free resolution of F_2 over A**, and Hom_A(D, F_2) is the complex V of section 6
with all powers of I, because Hom_A(C_s⊗K, F_2) = Hom_P(C_s, F_2[v_i]). The operation dual to τ(E)ξ(R) acts on c⊗y through the coproduct; the part that acts on C has no exterior factor.

*The contraction.* On K: τ_n ↦ v_n for the first n that occurs in a basis element, if τ_n does, otherwise zero. Call it h_K; it is only F_2-linear, which is enough.
Let h_C be the contraction of C, which solves d x = c with the elimination already stored. The differential of D is the usual one of a tensor product, so
1⊗h_K + h_C⊗(K → F_2 → K) is a contraction of D.

*The map.* Ψ: R → D with Ψ(1) = 1 and Ψ(g) = contraction of Σ a Ψ(g') for d g = Σ a g'. Nothing has to be solved in R, and the terms of `cmot` with a factor τ drop out.
A cocycle z of section 6 then has the value z(Ψ(g)) on each generator g. *Test:* these values must form an invertible matrix in each degree; the program checks it, and stops with an
error otherwise.

*Back to Ext over C* (`scripts/exact_map.py`). A class x over C is a set of generators at τ = 1; ι(x) is its part of least weight. For z in E_2 of Cτ lift it to the same set of generators over
F_2[τ]; its coboundary is divisible by τ, and π(z) is the quotient.

*Beyond the range.* Ψ is needed only at the start of an h_1-tower: with the word `exact`, `scripts/sphere_map.py` takes the images found here and carries them further by the linear equations of
section 7. The images there are consequences of the exact ones and of theorems, not computed from Ψ.

*In the basis of `cmot`* (`scripts/cmot_basis.py`). The values z(Ψ(g)) are the coordinates of z in the basis dual to the generators g, so they translate each named class within the range of Ψ.
Beyond it the translation T is carried on by T(h_i z) = h_i T(z), with the products of this program on the left and those of `cmot` on the right; both sides are maps of E_2 of Cτ, so this is a theorem
and a second value for one class would show an error. The sources of all d_r together with a basis of the elements on which all d_r vanish are a basis of E_2 in each degree (asserted), from which one reads
the indeterminacy: a source up to those of longer differentials and the elements with none, a target up to the targets of shorter ones.
s = 2w - n is determined by the degree. Multiplication by h_1 is an isomorphism on E_2 from s to s+1 for s ≥ 24 through stem 114 (computed). By the five lemma it is one on E_{r+1} one step
higher than on E_r, at worst, so with no differential longer than d_9 it is one on all pages from s = 32 on; the rows for s ≥ 40 come from this. The rules that prove d_r = 0 for all r are in the
first lines of the script.

*What no long differential hits.* (`scripts/h1_local.py`.) Andrews and Miller (arXiv:1710.08018, Proposition 6.3; their h_0, q_i, d_{r-1} are h_1, v_i, d_r here) invert h_1:

    h_1^{-1} E_2 = F_2[h_1^{±1}, v_1^2, v_2, v_3, ...],   d_2 v_{n+1} = h_1 v_n^2 for n ≥ 2,   and h_1, v_1^2, v_2 are permanent cycles.

So h_1^{-1} E_3 = F_2[h_1^{±1}, v_1^2, v_2]/(v_2^2) and there d_r = 0 for r ≥ 3. The localization is a map of spectral sequences: h_1 is a permanent cycle, and the colimit along h_1 is exact. Hence **a class of E_r, r ≥ 3, whose image in h_1^{-1} E_3 is not zero is not hit by d_r**. The image is read off a cocycle:

**Lemma.** Let s ≥ 1, let z = Σ c_x x be a cocycle of E_1 = F_2[v_0, v_1, ...]⊗X_s, and let c be the coefficient of the generator [s-0] = h_1^s. Then c is a polynomial in v_0, v_1^2, v_2, ..., and the image of z in
h_1^{-1} E_2 is h_1^s c with v_0 = 0. Its class in h_1^{-1} E_3 is h_1^s times the sum of the terms v_1^{2i} v_2^e, e ≤ 1, of c.

*Proof.* Let E = P/(t_1^2, t_2, ...). Restriction to E is an isomorphism after h_1 is inverted, and for s ≥ 1 multiplication by h_1 is one on H^s(E; M) = ker/im of the operator P^1 (loc. cit., Proposition 4.3).
On F_2[v_0, v_1, ...] the coaction v_n ↦ Σ v_i ⊗ t_{n-i}^{2^i} has the term t_1 only for n = 1, so P^1 is the derivation v_0 ∂/∂v_1; its kernel is F_2[v_0, v_1^2, v_2, ...] and its image is v_0 times the kernel.
Over E the resolution P⊗X_* of F_2 is an injective one too. A comodule map over the identity of F_2 to the minimal one, E⊗e_s with |e_s| = s, is given by functionals of degree s on P⊗X_s. The degrees of X_s are ≥ s, and h_1^s is the only
generator of degree s. So the functional is zero but on 1⊗h_1^s, and there it is 1, because h_1^s is not zero in H^s(E; F_2). A primitive Σ c_x x therefore goes to c e_s. This proves the first two claims.
In h_1^{-1} E_2 the d_2 is linear over F_2[h_1^{±1}, v_1^2, v_2], and all its values are in the ideal (v_2^2, v_3^2, ...). It is the Koszul differential of a regular sequence, so a cycle is, up to a boundary, in F_2[h_1^{±1}, v_1^2, v_2, v_3^2, v_4^2, ...]; there v_n^2 = h_1^{-1} d_2 v_{n+1} for n ≥ 2 makes every
monomial with a v_n^2 a boundary. What is left are the terms v_1^{2i} v_2^e, e ≤ 1, and no boundary changes these. ∎

In each degree there is at most one monomial v_1^{2i} v_2^e h_1^s, so the image is a number 0 or 1. Checks on the run for the cofibres (s ≤ 41, through stem 116): all exponents of v_1 in the coefficients c are even; the value is the same on z and
h_1 z (31,444 cases, 1,866 of them not 0); and it agrees with a computation without cocycles (`scripts/test_h1_local.py`): multiply by h_1 until stem < 5s - 10, where E_3 is its localization (loc. cit., Corollary 4.4), and see whether the
product is a target of d_2 (16,147 classes, 1,729 of them with the value 1; for 3,166 more the product leaves the tables). That known targets and products with h_2, h_3 have the value 0 says nothing: none lies in a degree with such a monomial.

*When all d_r vanish.* A run gives d_r for r ≤ R. `scripts/cmot_basis.py` proves d_r(x) = 0 for all r from this in three ways. In each of them only the classes with the value 0 in h_1^{-1} E_3 have to be looked at as targets:
d_r(x) = y has the value 0, and so has every v that represents y on E_{R+1}, R ≥ 2, because v is defined up to targets of d_q with q < r. In rule 3 it is therefore enough that a is injective on the classes with the value 0.

1. If in all degrees in which d_r(x), r > R, could lie nothing is left on E_{R+1}, there is nothing to hit.
   Only finitely many r have to be looked at: **for t > 0, E_2 is zero in filtrations above t, and t = w ≤ n.** Indeed a class v_0^a z_f of section 6 has power k < |e| for some e = q^J y, y in X_{s-1}.
   Each q_i, i ≥ 1, has degree at least 1 and X_{s-1} starts in degree s-1, so |e| ≤ t-s+1 and s+k ≤ t; and s ≤ t gives t ≤ 2t-s = n. So d_r(x) = 0 for r > w-f. (For t = 0 there is only
   F_2[v_0] in s = 0, which no differential hits.)
2. The set of classes on which all d_r vanish contains the targets of differentials and is closed under sums and under multiplication by h_0, ..., h_3, because these have no differentials and d_r is a
   derivation.
3. *Division.* Let a be a power of one of these h_i and suppose all d_q vanish on a x (for example a x = 0). Let r > R be least with d_r(x) = y ≠ 0. Then y is represented on E_{R+1} by some v ≠ 0, and a y = d_r(a x) = 0
   on E_r, so a v is on E_{R+1} a sum of targets of d_q with R < q < r. If all d_q vanish on every class that could have such a target, then a v = 0 on E_{R+1}. So if a is also injective on E_{R+1}
   in all degrees where y could lie, there is no such y.

The steps are repeated until nothing changes. This is an argument of this note, read by no expert; `scripts/test_permanent.py` tests the implementation with known differentials hidden.

## 9. The cofibres of 2, η and ν

Let M be the cofibre of 2, η or ν. The program finds E_2 and the d_r of the C-motivic Adams spectral sequence of M/τ from the differentials of the sphere alone; no new
resolution or lift is needed.

*η and ν.* Let q = q_1 = v_1/2 and a = 1 for η, a = 2 for ν. η_R(q) - q = t_1 and η_R(q²) - q² = v_1 t_1 + t_1² lie in Γ, so N = A{1, q^a} is a comodule, an extension of A by A. Its classes
[t_1] and [v_1 t_1 + t_1²], the coboundaries of v_1/2 and v_1²/4, generate Ext^1 in degree 1 and 2 (orders 2 and 4). Another generator is an odd multiple and gives an isomorphic
comodule: multiply the top cell by a unit of Z_(2). So N is BP_*(M). Its Ext is the cohomology of W = V + q^a V in L⊗X, with V = A⊗X:

    d(x + q^a y) = (dx + [d, q^a] y) + q^a dy.

[d, q^a] preserves the powers of I (asserted). As d(2^k z) = 2^k d(z) holds here too, R bits give E_2 and all d_r with r ≤ R, as in section 3.

*2.* 2A ∩ I^k = 2I^{k-1} for k ≥ 1. So the cofibre of 2: V → V, with I^{k-1} going to I^k, is V/2 with the images of the I^k as filtration: a complex over F_2 with basis v^J x and k = |J|. The coefficient of
v^K in d(v^J x) is an integer divided by 2^{|K|-|J|}, so it is known modulo 2 for |K| - |J| < R; what lies beyond is dropped.

*Names.* Section 6 applies to W mod I as to V, with two infinite towers: 1, and v_1^a over the unit of the top cell. The map from the bottom cell is the inclusion of V, that to the top cell takes y.
For V/2 the graded complex keeps |J|; the map to the top cell is the connecting map, d of a lift divided by v_0. A chain map θ over h_n is defined on L⊗X, so it acts on W by the same formula with θ
in place of d; no homotopy is needed.

*Why this is the Adams spectral sequence of M/τ.* Gheorghe-Wang-Xu (arXiv:1809.09290v3) prove this for S/τ in their section 9. Their argument applies to M/τ; this is an argument of this note, read by no expert.
Under their equivalence of categories (Theorem 4.13) M/τ corresponds to N = BP_*(M), because the attaching map corresponds to its class in Ext^0 or Ext^1. The proof of Proposition 9.2 does not use that the object is
the sphere: a tower of complexes C_a over that of N is an Adams tower if (1) its quotients are sums of retracts of shifts of Γ/I, (2) the maps C_{a+1} → C_a are zero on RHom_A(-, F_2). Let C be their relative
injective resolution of A, with C_a^s = I^{a-s} C^s.

- η, ν: take C_a⊗N. C^s⊗N is relative injective, so (1) is their Lemma 9.5. N is the sum of two copies of A as an A-module, so (2) follows from their Proposition 9.8.
- 2: take the images of C_a^s in C^s/2. The quotients are Γ⊗(I^k T/(I^{k+1} T + 2I^{k-1} T)) for C^s = Γ⊗T, T free over A, so (1) holds as in Lemma 9.5. For (2) split C over A as they do. On the summands with an identity the maps are
  zero as there. For the summand A one needs that Ī^{a+1} → Ī^a, powers of Ī = (v_1, v_2, ...) in A/2, is zero on Tor^A(-, F_2). For an A/2-module Y this is Tor^{A/2}(Y, F_2)⊗E[x], |x| = 1, naturally in Y, because the Koszul
  complex of (2, v_1, ...) becomes that of (v_1, ...) tensored with E[x], d x = 2 = 0. And Ī^{a+1} → Ī^a is zero on Tor^{A/2}(-, F_2) because Tor_i(Ī^a, F_2) lies in polynomial
  degree a + i (the powers of the ideal of the variables have linear resolutions), and Tor_i(Ī^{a+1}, F_2) in degree a + 1 + i. This is their Lemma 9.9 for A/2.

The tower of the complexes above is this one, computed with the minimal resolution; two such towers have the same spectral sequence from E_2 on.

*When all d_r vanish.* M/τ is a module over S/τ, not a ring. The rules of section 8 hold with x in E_2 of M/τ and a in that of the sphere: d_r is linear over classes on which all d_r vanish. The bound for r holds: both
cells satisfy f ≤ w (with weights counted from the cell) outside the infinite towers, and these are never targets. In addition the image of a permanent class of the bottom cell is permanent.

*What S/τ knows already.* Let h be h_0, h_1 or h_2 and let e = τe' be a class of Ext over C with h e = 0. Choose a cochain B with dB = τ h e'. Then (B, e) is a lift of e to Ext(M), and modulo τ it is (B, 0): the image of a class y of S/τ from the
bottom cell, where π(y) = h e'. So its differentials are images of those of y, as long as these are not zero there.

*Lifts.* A class over the top cell is determined only up to classes of the bottom cell; the choice in the tables has no meaning.

## 10. The groups and the multiplications by 2, η, ν and σ

The spectral sequence gives the quotients of a filtration of H^{s,t} = Ext_Γ^{s,2t}(A, A). `algnov groups` computes the groups. (An argument of this note, read by no expert.)

*The group.* C^s = A⊗X_s is free of finite rank over Z_(2) in each degree t, and for t > 0 the complex is acyclic over Q. So im d has full rank in the cocycles, and **H^{s,t} is the torsion of
the cokernel of the integer matrix M of d: C^{s-1} → C^s** in the basis v^J x. The rank ρ of M is the alternating sum of the ranks of C^{s-1}, C^{s-2}, ....

*Precision.* d is known up to errors that map I^k to I^{k+R}, so the entry (J, K) of M is known modulo 2^{R+|J|-|K|}, and M modulo 2^P with P = R - max|K| + min|J| ≥ R - t. **If the
Smith form of the computed matrix has ρ entries 2^a with a < P, they are the entries for M.** *Proof.* Write the computed matrix as UDV and M = U(D + 2^P E)V. The entries of D that are not
among the ρ are divisible by 2^P. On the ρ×ρ block D + 2^P E = D(1 + 2F), and clearing with it leaves entries divisible by 2^P. The rank of M is ρ, so they vanish. ∎ The program counts to ρ and asserts a < P, so a run
that ends has proved its orders.

Rows are left out by exactness: if a cocycle z of C^{s-1} has a unit at f, then dz = 0 makes the row of f a combination of the others.

*Filtration.* F^k H is what cocycles in I^k represent. A basis of the cocycles whose leading forms are independent over F_2[v_0] gives F^k H as the span of 2^{max(0, k-j)} z, with j the power of I of z. The coefficient of v^K
is known modulo 2^{adic-|K|}; the program asserts that each leading form lies below that bound.

*Products.* If η_R(y) - y is integral for a y in L, then z ↦ d(y z) for cocycles z is multiplication by its class in Ext^1, up to sign, since d(yz) is the connecting map of the extension of
section 9. Used are y = q_1 for η, q_1² for ν, and q_1⁴ + 2q_1q_2 = (v_1⁴ + 8v_1v_2)/16 for σ, a generator of Ext^1 in degree 4 up to a unit (its order there is 16). That d(yz) is again an integral cocycle is asserted each time.
