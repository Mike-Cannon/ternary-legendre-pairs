import Legendre
namespace Legendre
def found44A : Word 44 := #v[0, 0, 0, 2, 1, 1, 0, 1, 1, 0, 2, 0, 1, 1, 1, 1, 2, 1, 0, 2, 1, 1, 0, 0, 0, 1, 2, 2, 0, 2, 2, 0, 1, 0, 2, 2, 2, 2, 1, 2, 0, 1, 2, 2]
def found44B : Word 44 := #v[0, 0, 2, 0, 0, 1, 1, 0, 2, 1, 2, 1, 2, 2, 2, 0, 1, 0, 1, 2, 1, 1, 0, 0, 1, 0, 0, 2, 2, 0, 1, 2, 1, 2, 1, 1, 1, 0, 2, 0, 2, 1, 2, 2]
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem found44 : IsPair found44A found44B := check_sound _ _ (by unfold Check; decide)
#print axioms found44
end Legendre
