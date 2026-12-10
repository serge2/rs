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
guaranteed. Past the budget it returns `{error, uncorrectable}` instead of
handing back a plausible-looking block.

Programmer errors — wrong input type, `Nsym` out of range, a symbol that is
not a byte, duplicate or out-of-range erasures — raise `badarg` with the
reason in the tuple. Data errors are returned as `{error, Reason}`. The
result type follows the input type: pass a list, get a list; pass a binary,
get a binary.

The library starts no process and has no supervisor. Its only side effect
is a couple of `persistent_term` entries (GF tables and all 32 generator
polynomials), installed once when the modules load.

## Building and checking (rebar3)

```sh
rebar3 compile                       # warnings_as_errors
rebar3 ct                            # Common Test suite, 21 cases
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

Reference numbers (240-byte block, `Nsym = 10`, 2000 iterations, OTP 27):

| operation              | us/block |
|------------------------|----------|
| encode                 | ~398     |
| decode, clean block    | ~96      |
| decode, 1 error        | ~144     |
| violations             | ~90      |

## License

MIT, see [LICENSE](LICENSE).
