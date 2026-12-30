"""Match wall-reuse and the immutable operator to the serial heat and interface references."""
from material_reduce_verify import main

POLICIES = ("wall-reuse", "operator")

if __name__ == "__main__":
    main(POLICIES)
