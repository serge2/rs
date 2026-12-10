-module(rs_bench_SUITE).

%% Throughput measurement, not an assertion suite: it prints timings so
%% that a decoder change can be compared against the recorded numbers.
%% It runs only when asked for, so a plain `rebar3 ct' stays fast and
%% quiet:
%%   RS_BENCH=1 rebar3 ct --suite=test/rs_bench_SUITE

-export([all/0, init_per_suite/1, end_per_suite/1]).
-export([throughput/1]).

-define(BLOCKS, 2000).
-define(NSYM, 10).

all() -> case os:getenv("RS_BENCH") of
             false -> [];
             _ -> [throughput]
         end.

init_per_suite(Config) -> Config.
end_per_suite(_Config) -> ok.

throughput(_Config) ->
    Data = binary:copy(<<"rs-bench">>, 30),            % 240 payload bytes
    Codeword = rs:encode(Data, ?NSYM),
    Damaged = flip_byte(Codeword, 7),
    {ok, Data, []} = rs:decode(Codeword, ?NSYM),
    {ok, Data, [{7, _, _}]} = rs:decode(Damaged, ?NSYM),
    report("encode", fun() -> rs:encode(Data, ?NSYM) end),
    report("decode, clean block", fun() -> rs:decode(Codeword, ?NSYM) end),
    report("decode, 1 error", fun() -> rs:decode(Damaged, ?NSYM) end),
    report("violations", fun() -> rs:violations(Codeword, ?NSYM) end).

report(Name, F) ->
    {Micros, _} = timer:tc(fun() -> repeat(?BLOCKS, F) end),
    ct:pal("~ts: ~p blocks in ~p us (~.2f us/block)~n",
           [Name, ?BLOCKS, Micros, Micros / ?BLOCKS]).

repeat(N, F) -> repeat(N, F, ok).
repeat(N, F, _Acc) when N > 0 -> repeat(N - 1, F, F());
repeat(0, _F, Acc) -> Acc.

flip_byte(Bin, Pos) ->
    <<Head:Pos/binary, Old, Rest/binary>> = Bin,
    <<Head/binary, (Old bxor 16#ff), Rest/binary>>.
