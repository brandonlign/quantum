# Verification

- `release16/`: the [[16,5,5]] proof. `check16.py` checks the Farkas
  certificates, the parity identity, the length-eight lemma, the eight-qubit
  code lists and the label elimination; `control16.py` is its positive
  control. The lengthening census, the label search over 3,914 classes and
  the direct extension search are kept as a second check.
  `release16/replay.sh` runs them.
- `certificates/16/`, `certificates/17/`: exact enumerator certificates,
  checked by `replay_certificates.py`.
- `check_crossing.py`, `check_constructions.py`, `check_kernel_argument.py`,
  `check_local_classification.py`: finite checks for the [[17,3,6]] proof.
- `data/`: inputs for those checks.

Commands and expected output are in [REPRODUCING.md](../REPRODUCING.md).
