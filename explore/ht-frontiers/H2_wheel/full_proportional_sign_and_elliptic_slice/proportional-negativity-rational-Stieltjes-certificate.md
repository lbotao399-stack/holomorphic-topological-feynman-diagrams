# Purely rational certificate of the universal proportional-split sign
Independent proof of the earlier exact result for the complete opposite-spoke Q/8 marginal at arbitrary positive terminal response and any proportional split. The previous 25 Bernstein coefficient signs used rational root isolation plus certified atan evaluation; **this replay evaluates no arctangent and uses only rational arithmetic and polynomial root isolation**. Scope remains proportional split, not the full split-fibre or global period.

Write U=1/√T and Φ(T)=atan(U)/U=∫₀¹ T/(T+x) dμ(x), where dμ=dx/(2√x). Let p_n be the monic polynomial orthogonal to all lower powers for a positive measure ν, and define q_n(−T)=∫ [p_n(−T)−p_n(x)]/(T+x) dν(x). Orthogonality of the degree-(n−1) quotient gives the identity
∫ (T+x)^(-1) dν − q_n(−T)/p_n(−T)
= p_n(−T)^(-2)∫ p_n(x)²/(T+x)dν >0.
The signed proof only needs n=2 with moments μ_k=1/(2k+1) and weighted moments for x dμ. Multiplying the lower bound for ν=μ by T and subtracting the lower bound for ν=x dμ from one yields
L(T)=5T(21T+11)/[3(35T²+30T+3)] < Φ(T) < (945T²+735T+64)/[15(63T²+70T+15)] = U_+(T).
The denominator positivity is obvious for T>0.

For each physical coefficient after both Bernstein elevations and its common positive polynomial divider, the sign is that of a(s)+b(s)Φ(s²+2s). The exact replay checks both a+bL and a+bU_+ are negative everywhere on s>0: after clearing their certified positive denominators, every numerator is negative at s=1 and has no positive real root. This works for all 25 nonzero independent coefficients, not merely a subset; the same three coefficients are exactly zero. It proves both strict proportional negativity and a quite inexpensive rational route for future weighted, nonproportional split enclosures. This rational majorant is distinct from the exact original angular function and does not integrate any additional shape by itself.

Replay: proportional-negativity-rational-Stieltjes-certificate-replay.py.
