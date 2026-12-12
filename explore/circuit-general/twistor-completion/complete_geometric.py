"""Optional exact producer using complete proved-support interpolation."""
import complete
import complete_mixed
from geometric_interpolation import reconstruct


if __name__ == "__main__":
    complete.reconstruct = reconstruct
    complete_mixed.main()
