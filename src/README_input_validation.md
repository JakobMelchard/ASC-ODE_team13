# Basic input validation tests

I added a few simple checks for inputs that might cause problems when solving an ODE.

The tests cover:
- A valid time interval and initial state
- Zero, negative, NaN and infinite step sizes
- An end time that is not after the start time
- Missing initial values or values containing NaN / infinity

To run the tests from the project root (with g++):

```bash
g++ -std=c++17 -Wall -Wextra tests/test_input_validation.cpp -o test_inputs
./test_inputs
```

Expected output:

```text
All input validation tests passed.
```

**Note:** These tests currently check the small `validate_inputs` helper in
`src/input_validation.hpp`. The helper has not been connected to the existing
ODE solvers yet. That should be done separately if the team wants these
checks to run before solving. The example assumes forward integration,
where the end time is greater than the start time.
