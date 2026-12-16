# u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/daviddika/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/daviddika/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

An entry for make.fun's "Divisor Sum Sprint: Fastest Python":
given up to 128 integers below 2^62, print the sum of all positive
divisors of each, as fast as possible in Python 3.13. The hidden
tests mix primes, semiprimes, prime powers, smooth numbers and
strong pseudoprimes, so the program is a small factorisation
engine tuned for that range.

## How it works

`main.py` reads the single case file from `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes one exact answer per line to the
matching file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).
Each number is factored cheapest-test-first:

- one gcd against the product of the primes up to 47 strips all
  small factors of a smooth number in a single C call;
- a deterministic Miller-Rabin test with a size-tiered base set
  (three bases below 2^32, up to the seven bases that decide
  every integer below 2^64) recognises primes immediately;
- perfect squares and cubes split by exact integer root, so a
  squared prime near 2^31 never reaches Pollard's rho;
- composite remainders are screened against the primes from 53
  to 1000 packed into primorial chunks (one gcd per chunk), and
  a few Fermat steps catch products of two very close primes;
- the rest go to Pollard's rho in Brent's form, inner loops
  unrolled eight ways, the polynomial seeded from the number
  itself so no planted constant can stall it. Once rho has run
  long enough that the smallest factor must be large, a Pollard
  p-1 stage at smoothness bounds 800 and 2500 — both evaluated
  with the C implementation of `pow` — gets one chance to split
  the number before rho resumes.

Repeated inputs are answered from a cache, and all arithmetic is
exact, so divisor sums past 2^64 come out right.

## Run it

```sh
mkdir -p /tmp/in /tmp/out
printf '3\n12\n999999937\n4611686018427387903\n' > /tmp/in/case.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out \
  python3 -P -s main.py
cat /tmp/out/case.out
```

Running it twice produces byte-identical output; there is no
randomness, clock, or network involved.

## License

MIT — see [LICENSE](LICENSE).

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
