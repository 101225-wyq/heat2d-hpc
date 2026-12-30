"""Check compact interiors with both wall kernels, with and without reuse."""
from material_reduce_verify import main
from material_wall_run import POLICIES


if __name__ == "__main__":
    main(POLICIES)
