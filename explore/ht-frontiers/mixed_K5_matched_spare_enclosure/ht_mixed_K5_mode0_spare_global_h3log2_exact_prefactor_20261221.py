from fractions import Fraction as F

# I(n)=int_R (1+z²)^(-n-1/2) dz; I(1)=2 by z/sqrt(1+z²).
def I(n):
    p=F(2)
    for j in range(2,n+1):
        p*=F(2*j-2,2*j-1)
    return p
site_mass0=I(2)
small_mass=I(3)
small_second=I(2)-I(3)
assert (site_mass0,small_mass,small_second/small_mass)==(F(4,3),F(16,15),F(1,4))
# Quartic Lorentz zeroth mass is π/2, and second mass equals it by w↔1/w.
spare_mass_per_pi=F(1,2)
def coefficient(p,is_y):
    # w² beta mean is one. J0 normalized derivative is -E[beta u²]/2=-1/8.
    j0=F(-1,8) if is_y else F(0)
    return (j0-p)*small_mass + 2*p*p*small_second
cx=coefficient(F(1),False)
cy=coefficient(F(1,2),True)
assert cx==cy==F(-8,15)
# 8π√π × (1/(8π))² × 2/π = 1/(4π^(3/2)).
density_prefactor_per_inverse_pi3_2=F(1,4)
per_radius_before_height_area=(cx+cy)*site_mass0*spare_mass_per_pi*density_prefactor_per_inverse_pi3_2
assert per_radius_before_height_area==F(-8,45)
per_radius=per_radius_before_height_area/2
assert per_radius==F(-4,45)
print("h^3 log(1/h)^2 coefficient times sqrt(pi):",per_radius/3)
