import Legendre
namespace Legendre
def found35A : Word 35 := #v[1, 2, 0, 1, 0, 0, 1, 2, 2, 0, 2, 0, 1, 0, 1, 0, 1, 1, 2, 1, 0, 2, 2, 1, 0, 1, 1, 2, 2, 0, 2, 2, 2, 1, 0]
def found35B : Word 35 := #v[1, 0, 2, 1, 1, 0, 0, 2, 1, 2, 0, 1, 1, 0, 1, 1, 1, 0, 0, 2, 2, 2, 2, 0, 0, 2, 0, 2, 2, 2, 0, 1, 1, 1, 2]
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem found35 : IsPair found35A found35B := check_sound _ _ (by unfold Check; decide)
#print axioms found35
end Legendre
