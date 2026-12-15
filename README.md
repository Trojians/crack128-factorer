# crack128-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Trojians/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Trojians/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest Python 3.13 factorer for up to 128 integers below 2^62. Small factors come out with one gcd against the primorial of the primes up to 1000; squares and cubes are recognised directly; primality is deterministic Miller-Rabin (proven size tiers, then the seven Sinclair bases below 2^64). The remaining composites are weeded by a short packed Pollard-Brent run, then Pollard p-1 stage 1+2 (one C `pow` for lcm(1..1000), then the primes to 20000 by prime gaps), then packed Pollard-Brent in earnest: several cofactors share one group modulus of about 372 bits, so a single rho iteration advances every walk at once and one batched gcd tests them all. Split numbers leave the group and the modulus shrinks around the survivors; staged budgets regroup survivors so the hardest semiprimes share a modulus instead of each paying for its own walk. Standard library only, deterministic seeds.

## Run it

```sh
python3.13 main.py < sample.txt
```

The grader mounts one test case at `/input/<id>.in`; the program writes one line of prime factors per number to `/output/<id>.out`. With no input file mounted it reads standard input and writes standard output, so the sample above works too. It never chmods `/output` itself.

---

<sub>Entered on [make.fun](https://make.fun/?ref=zt1sj6ze&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
