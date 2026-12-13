-module(rs_bench_SUITE).

%% Throughput measurement, not a correctness check: it compares the list
%% based codec (rs) with the binary native one (rs_bin) and prints both
%% wall time and the allocation the two leave behind.
%%
%% It runs only when asked for, so a plain `rebar3 ct' stays fast:
%%   RS_BENCH=1 rebar3 ct -v --suite=test/rs_bench_SUITE
%%   RS_BENCH_ROUNDS=20 rebar3 ct -v --suite=test/rs_bench_SUITE
%%
%% RS_BENCH_ROUNDS (default 5) sets how many rounds are measured.  One
%% warm call is enough for the time, but not for memory: rs turns every
%% binary into a list of N heap cells and rebuilds a copy on the way out,
%% so the collector work only shows up across many calls.

-export([all/0, init_per_suite/1, end_per_suite/1]).
-export([compare/1]).

-define(NSYM, 10).

-record(gc, {words = 0}).

all() -> case os:getenv("RS_BENCH") of
             false -> [];
             _ -> [compare]
         end.

init_per_suite(Config) -> Config.
end_per_suite(_Config) -> ok.

compare(_Config) ->
    Rounds = round_count(),
    lists:foreach(fun(K) -> measure_block(K, Rounds) end, [40, 223]),
    lists:foreach(fun(K) -> measure_stream(K, Rounds) end, [32, 128, 223]).

%%--------------------------------------------------------------------
%% one block, both implementations
%%--------------------------------------------------------------------

measure_block(K, Rounds) ->
    Data = random_binary(K),
    CwBin = rs_bin:encode(Data, ?NSYM),
    Damaged = flip(CwBin, 7),
    %% both implementations must agree before their numbers mean anything
    {ok, Data, []} = rs:decode(CwBin, ?NSYM),
    {ok, Data, [{7, _, _}]} = rs_bin:decode(Damaged, ?NSYM),
    ct:pal("~n== block: ~p payload + ~p parity symbols, ~p rounds ==~n",
           [K, ?NSYM, Rounds]),
    report("rs encode (bin)", fun() -> rs:encode(Data, ?NSYM) end, Rounds),
    report("rs encode (list)",
           fun() -> rs:encode(binary_to_list(Data), ?NSYM) end, Rounds),
    report("rs_bin encode", fun() -> rs_bin:encode(Data, ?NSYM) end, Rounds),
    report("rs violations (bin)",
           fun() -> rs:violations(CwBin, ?NSYM) end, Rounds),
    report("rs violations (list)",
           fun() -> rs:violations(binary_to_list(CwBin), ?NSYM) end, Rounds),
    report("rs violations (damaged)",
           fun() -> rs:violations(Damaged, ?NSYM) end, Rounds),
    report("rs is_valid (damaged)",
           fun() -> rs:is_valid(Damaged, ?NSYM) end, Rounds),
    report("rs_bin violations",
           fun() -> rs_bin:violations(CwBin, ?NSYM) end, Rounds),
    report("rs decode clean (bin)",
           fun() -> rs:decode(CwBin, ?NSYM) end, Rounds),
    report("rs decode clean (list)",
           fun() -> rs:decode(binary_to_list(CwBin), ?NSYM) end, Rounds),
    report("rs_bin decode clean",
           fun() -> rs_bin:decode(CwBin, ?NSYM) end, Rounds),
    report("rs decode 1 error (bin)",
           fun() -> rs:decode(Damaged, ?NSYM) end, Rounds),
    report("rs decode 1 error (list)",
           fun() -> rs:decode(binary_to_list(Damaged), ?NSYM) end, Rounds),
    report("rs_bin decode 1 error",
           fun() -> rs_bin:decode(Damaged, ?NSYM) end, Rounds).

%%--------------------------------------------------------------------
%% many blocks of one payload, i.e. what a framing layer would do: here
%% allocation, not algebra, decides the cost.  Chunk sizes stay inside
%% the 255 symbol limit (223 payload + 32 parity is the largest legal).
%%--------------------------------------------------------------------

measure_stream(K, Rounds) ->
    Blocks = max(1, 8192 div K),
    Data = random_binary(K * Blocks),
    Chunks = [binary:part(Data, I * K, K) || I <- lists:seq(0, Blocks - 1)],
    Coded = [rs_bin:encode(C, ?NSYM) || C <- Chunks],
    ct:pal("~n== stream: ~p blocks x ~p bytes (~p bytes per call), ~p rounds ==~n",
           [Blocks, K, K * Blocks, Rounds]),
    report("rs     encode stream",
           fun() -> [rs:encode(C, ?NSYM) || C <- Chunks] end, Rounds),
    report("rs_bin encode stream",
           fun() -> [rs_bin:encode(C, ?NSYM) || C <- Chunks] end, Rounds),
    report("rs     decode stream",
           fun() -> [rs:decode(C, ?NSYM) || C <- Coded] end, Rounds),
    report("rs_bin decode stream",
           fun() -> [rs_bin:decode(C, ?NSYM) || C <- Coded] end, Rounds).

%%--------------------------------------------------------------------
%% measurement helpers
%%--------------------------------------------------------------------

report(Name, F, Rounds) ->
    {Micros, Gc} = time(F, Rounds),
    ct:pal("  ~-28s ~9.1f us/call  ~12.1f words/call~n",
           [Name, Micros / Rounds, Gc#gc.words / Rounds]).

time(F, Rounds) ->
    _ = F(),                                       %% warm up
    Before = gc_stats(),
    {Micros, _} = timer:tc(fun() -> loop(Rounds, F, ok) end),
    {Micros, diff_gc(Before, gc_stats())}.

loop(0, _F, Acc) -> Acc;
loop(N, F, _Acc) -> loop(N - 1, F, F()).

%% statistics(garbage_collection) = {GarbAge, WordsReclaimed, _}: the
%% reclaimed word count is the honest allocation proxy, because every
%% word allocated inside the loop is eventually reclaimed by a GC.
%% statistics(garbage_collection) = {GarbAge, WordsReclaimed, _}.  The
%% reclaimed word count is the allocation proxy: every word allocated in
%% the loop is reclaimed by some collection later.  The process_info
%% minor_gcs counter is deliberately NOT used: it resets on every major
%% collection, which produces negative differences across a long bench.
gc_stats() ->
    {_, Words, _} = erlang:statistics(garbage_collection),
    #gc{words = Words}.

diff_gc(#gc{words = A}, #gc{words = B}) ->
    #gc{words = max(0, B - A)}.

round_count() ->
    case os:getenv("RS_BENCH_ROUNDS") of
        false -> 5;
        S -> list_to_integer(S)
    end.

random_binary(N) -> crypto:strong_rand_bytes(N).

flip(Bin, Pos) ->
    <<Head:Pos/binary, Old, Rest/binary>> = Bin,
    <<Head/binary, (Old bxor 16#ff), Rest/binary>>.
