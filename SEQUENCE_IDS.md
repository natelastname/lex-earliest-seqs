# Sequence identifiers

The required `x_number` is the project's primary key. Built-ins get an
`X` followed by six digits, allocated in the order they join the project.
Use the next number for a new built-in and keep existing assignments stable.

The optional `oeis` field records the official A-number for the same
sequence. Leave it as `None` when there is no confirmed OEIS entry.
Adding an OEIS number, alias, or description does not change the X-number or
the generator cache key. The CLI and registry accept X-numbers, registered
OEIS A-numbers, names, and aliases. Use `lex-earliest-seqs info` to see a
sequence's description and aliases.

## Built-in assignments

The initial X-numbers follow each current sequence's first registration in
`master` history. Sequences added together follow their registration order.
The previous ID column covers the catalog immediately before this change.

| X-number | OEIS | Previous ID | Sequence |
| --- | --- | --- | --- |
| `X000000` | `A336957` | `A336957` | Enots--Wolley |
| `X000001` | `A338833` | `A338833` | Binary Enots--Wolley |
| `X000002` | `A399457` | `A399457` | Forced-squarefree Enots--Wolley |
| `X000003` | | `X000000` | Squarefree-semiprime EW |
| `X000004` | `A399694` | `X000001` | Biprimary EW |
| `X000005` | | `X000002` | Triprimary EW |
| `X000006` | | `X000004` | Exact-triprimary EW |
| `X000007` | | `X000003` | Squarefree triprimary EW |
| `X000008` | | `X000005` | Squarefree exact-triprimary EW |
| `X000009` | | `X000006` | Every-second-prime EW |
| `X000010` | | `X000007` | Every-third-prime EW |
| `X000011` | | `X000008` | Every-fourth-prime EW |
| `X000012` | | `X000009` | Square-index-prime-only EW |
| `X000013` | | `X000010` | Power-of-two-index-prime-only EW |
| `X000014` | | `X000011` | Self-power-index-prime-only EW |
| `X000015` | | `X000012` | Full-return EW for `(2,3)` |
| `X000016` | | `X000013` | Full-return EW for `(2,5)` |
| `X000017` | | `X000014` | Full-return EW for `(3,5)` |
| `X000018` | `A357578` | `A357578` | XOR-popcount |

The primary EW variants restrict the number of distinct prime factors to
`{2}` for biprimary, `{2, 3}` for triprimary, and `{3}` for exact-triprimary.
The independent squarefree restriction forbids repeated prime factors.

For the every-`k`th-prime variants, a term must have at least one prime
factor with index divisible by `k`. Other primes remain legal as cofactors.
The square, power-of-two, and self-power index variants instead restrict
every noninitial prime factor to the selected set of prime indices.

For full-return EW with target pair `(p,q)`, whenever the previous term is
divisible by neither `p` nor `q`, a candidate divisible by one of the two
primes must be divisible by both.

## Upgrading from the previous catalog

Python callers use `SequenceDefinition(x_number=...)` and
`definition.x_number`. Update older X-number references using the table
above. A-number and alias lookups continue to work.

New caches are written to `v3/Xnnnnnn.pkl` under the configured cache
directory. Runs compute fresh prefixes in this directory. Old cache files
remain in their original locations.
