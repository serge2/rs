# rs — Reed-Solomon ECC over GF(256)

A systematic code: a codeword is `Data ++ Parity`, so the payload stays
readable without decoding. GF(256) with primitive polynomial `0x11d` and
primitive element α = 2; generator roots start at α^0 — the QR code
conventions.

## API

```erlang
rs:encode(Data, Nsym)                -> binary() | [byte()]   % Data ++ Parity
rs:parity(Data, Nsym)                -> binary() | [byte()]
rs:decode(Codeword, Nsym)            -> {ok, Data, Corrections} | {error, Reason}
rs:decode(Codeword, Nsym, Erasures)  -> {ok, Data, Corrections} | {error, Reason}
rs:decode_only(Codeword, Nsym)       -> {ok, Data} | {error, Reason}
rs:violations(Codeword, Nsym)        -> non_neg_integer()  % non-zero syndromes
rs:is_valid(Codeword, Nsym)          -> boolean()  % stops at the first one
rs:max_errors(Nsym)                  -> non_neg_integer()
rs:max_erasures(Nsym)                -> non_neg_integer()
```

```erlang
1> Codeword = rs:encode(<<"recover me">>, 10).
2> {ok, <<"recover me">>, []} = rs:decode(Codeword, 10).
3> <<Head:5/binary, _, Tail/binary>> = Codeword.
4> {ok, <<"recover me">>, [{5, 99, 101}]} = rs:decode(<<Head/binary, 99, Tail/binary>>, 10).
```

`Corrections` is a list of `{CodewordIndex, ReceivedByte, CorrectedByte}`.

## Limits and errors

A codeword is at most 255 symbols and `Nsym` is in `1..32`. The decoder
corrects `E` errors at unknown positions plus `A` erasures at known
positions whenever `2*E + A =< Nsym`; within that budget correction is
guaranteed. Past the budget it returns `{error, uncorrectable}` rather
than a block it cannot justify: a repair that leaves a non-zero syndrome
is refused. What it cannot refuse is a decode that lands on a *different*
codeword — there the syndromes really are zero, and no decoder can tell
the two apart. So past the budget the payload is simply not trustworthy.

Reed-Solomon is error correction, not an integrity check. If the payload
matters, put a CRC (or a MAC) in front of it: that is what turns a rare
miscorrection into a reported failure.

`Nsym = 1..4` protects against roughly one damaged symbol. Measured on
random blocks carrying one error more than the budget can repair (that is
`t + 1` errors with `t = Nsym div 2`, in a 255-symbol word), a decode that
returns `{ok, ...}` with wrong data happens in ~99% of the cases at
`Nsym = 2`, ~49% at `Nsym = 4` and ~16% at `Nsym = 6`; at `Nsym >= 16` the
sample of 5000 found none. For a noisy radio channel start at `Nsym = 8`
or more.

Programmer errors — wrong input type, `Nsym` out of range, a symbol that is
not a byte, a list that does not end in `[]`, duplicate or out-of-range
erasures — raise `badarg` with the reason in the tuple. Data errors are
returned as `{error, Reason}`. The
result type follows the input type: pass a list, get a list; pass a binary,
get a binary. `violations/2` and `is_valid/2` apply the same block limits as
the codec, so neither of them calls a block the decoder would reject a
valid codeword.

The library starts no process and has no supervisor. Its only side effect
is a couple of `persistent_term` entries (GF tables and all 32 generator
polynomials), installed once when the modules load.

## Building and checking (rebar3)

```sh
rebar3 compile                       # warnings_as_errors
rebar3 ct                            # Common Test suite, 24 cases
rebar3 xref                          # calls, unused locals, deprecations
rebar3 dialyzer                      # success typing, PLT under _build
rebar3 do compile,ct,xref,dialyzer   # everything at once
```

`rebar3 as prod compile` produces beams without `debug_info`; test beams
are built with `debug_info` and cover enabled.

### Benchmark

A separate suite, disabled by default (`all() -> []`) and switched on by an
environment variable:

```sh
RS_BENCH=1 rebar3 ct -v --suite=test/rs_bench_SUITE
```

Reference numbers (`Nsym = 10`, 100 rounds, OTP 27, x86-64; the suite
prints the full set, including the allocation per call):

| operation                     | us/block |
|-------------------------------|----------|
| encode, 223-byte payload      | ~37      |
| decode, clean block, 223 B    | ~32      |
| decode, 1 error, 223 B        | ~51      |
| violations, 223 B             | ~29      |
| is_valid, damaged 223 B       | ~5       |

Chunk geometry matters more than anything else in the table: the same
8 KB costs ~1390 us to decode as 256 blocks of 32 bytes and ~990 us as
36 blocks of 223 bytes.

## License

MIT, see [LICENSE](LICENSE).
