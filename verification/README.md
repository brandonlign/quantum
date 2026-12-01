# Verification

- `release16/`: the [[16,5,5]] proof: Farkas certificates, parity identity,
  lengthening census, label check, and the direct
  extension search kept as a second check. `release16/replay.sh` runs them.
- `certificates/16/`, `certificates/17/`: exact enumerator certificates,
  checked by `replay_certificates.py`.
- `check_crossing.py`, `check_constructions.py`, `check_kernel_argument.py`,
  `check_local_classification.py`: finite checks for the [[17,3,6]] proof.
- `data/`: inputs for those checks.

Commands and expected output are in [REPRODUCING.md](../REPRODUCING.md).
