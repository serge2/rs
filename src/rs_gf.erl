%%%-------------------------------------------------------------------
%%% @doc GF(2^8) arithmetic: the finite field used by Reed-Solomon.
%%%
%%% Internal support module; {@link rs} is the public API.
%%%
%%% The field is GF(256) built with the QR-code primitive polynomial
%%% 0x11d (x^8 + x^4 + x^3 + x^2 + 1) and the primitive element
%%% alpha = 2.  Elements are integers 0..255; addition is XOR.
%%%
%%% Multiplication is table driven: the exp table (alpha^i for
%%% i in 0..510, doubled so products need no modulo) and the log table
%%% are built once per node and shared through {@code persistent_term}:
%%% no server process, no ETS table, no read-side copy.
%%%
%%% The tables are installed by the {@code -on_load} callback, i.e. as
%%% soon as this module is loaded — no application, no supervisor, no
%%% explicit init call by the user.  An {@code on_load} hook may call
%%% functions of its own module (verified on OTP 26 and 27), so the
%%% builder lives here as well.  {@link tables/0} still falls back to
%%% building on demand, for example after a code change that dropped the
%%% persistent term; a race between two builders is benign, both compute
%%% the same value.
%%% @end
%%%-------------------------------------------------------------------
-module(rs_gf).

-on_load(module_init/0).

-export([tables/0,
         mul_fun/0,
         alpha/1,
         log/1,
         mul/2,
         divide/2,
         inv/1,
         pow/2,
         add/2,
         is_element/1]).

-export_type([element/0]).

-type element() :: 0..255.

-define(PRIM_POLY, 16#11d).      %% x^8 + x^4 + x^3 + x^2 + 1
-define(FIELDSIZE, 256).
-define(GROUPSIZE, 255).         %% order of the multiplicative group
-define(TKEY, {?MODULE, tables}).

%%--------------------------------------------------------------------
%% api
%%--------------------------------------------------------------------

%% Load-time hook: install the tables before the first call lands.
%% Must return ok: the code server treats anything else as a load
%% failure (OTP 26 checks the return value, not just exceptions).
-spec module_init() -> ok.
module_init() ->
    persistent_term:put(?TKEY, build_tables()),
    ok.

%% @doc Return the cached tables as {ExpTuple, LogTuple}.
%% ExpTuple[I + 1] = alpha^I for I in 0..510 (index is taken mod 255 at
%% call sites that may exceed 255), LogTuple[X + 1] = log_alpha(X).
-spec tables() -> {tuple(), tuple()}.
tables() ->
    try persistent_term:get(?TKEY)
    of T -> T
    catch error:badarg -> build_and_cache()
    end.

-spec alpha(non_neg_integer()) -> element().
alpha(I) ->
    {Exp, _} = tables(),
    element(1 + I rem ?GROUPSIZE, Exp).

-spec log(element()) -> non_neg_integer().
log(0) -> erlang:error(badarg);
log(X) ->
    {_, Log} = tables(),
    element(1 + X, Log).

%% @doc Return a multiplication closure with the tables already bound.
%% Calling `rs_gf:mul/2' inside a K x Nsym loop pays a table lookup on
%% every symbol; a codec that fetches this fun once keeps the field
%% arithmetic defined in one place and still calls exactly the same
%% guards and tables.
-spec mul_fun() -> fun((element(), element()) -> element()).
mul_fun() ->
    {Exp, Log} = tables(),
    fun(A, B) -> mul_tbl(A, B, {Exp, Log}) end.

mul_tbl(0, _, {_, _Log}) -> 0;
mul_tbl(_A, 0, {_, _Log}) -> 0;
mul_tbl(A, B, {Exp, Log}) ->
    %% LA + LB =< 508 < 510, the exp table is doubled exactly for this.
    element(1 + element(1 + A, Log) + element(1 + B, Log), Exp).

%% @doc Field multiplication (XOR of exponents in log domain).
-spec mul(element(), element()) -> element().
mul(A, B) -> mul_tbl(A, B, tables()).

%% @doc Field division.  Division by zero is a programming error.
-spec divide(element(), element()) -> element().
divide(_A, 0) -> erlang:error(badarg);
divide(0, _) -> 0;
divide(A, B) ->
    {Exp, Log} = tables(),
    LA = element(1 + A, Log),
    LB = element(1 + B, Log),
    element(1 + (LA - LB + ?GROUPSIZE) rem ?GROUPSIZE, Exp).

%% @doc Multiplicative inverse; inv(0) is a programming error.
-spec inv(element()) -> element().
inv(0) -> erlang:error(badarg);
inv(A) ->
    {Exp, Log} = tables(),
    LA = element(1 + A, Log),
    element(1 + (?GROUPSIZE - LA), Exp).

%% @doc alpha raised to an arbitrary (possibly negative) power, used by
%% the Chien search and by Forney's formula.
-spec pow(element(), integer()) -> element().
pow(A, N) when is_integer(N), N < 0 -> inv(pow(A, -N));
pow(0, 0) -> 1;
pow(0, _) -> 0;
pow(1, _) -> 1;
pow(A, N) ->
    {Exp, Log} = tables(),
    LA = element(1 + A, Log),
    element(1 + (LA * N) rem ?GROUPSIZE, Exp).

%% @doc Field addition, i.e. bitwise XOR.
-spec add(element(), element()) -> element().
add(A, B) -> A bxor B.

-spec is_element(term()) -> boolean().
is_element(X) when is_integer(X), X >= 0, X < ?FIELDSIZE -> true;
is_element(_) -> false.

%%--------------------------------------------------------------------
%% internals
%%--------------------------------------------------------------------

%% ExpTuple[I + 1] = alpha^I for I in 0..510, LogTuple[X + 1] = log(X).
-spec build_tables() -> {tuple(), tuple()}.
build_tables() ->
    Exp = exp_list(1, [], 0),
    ExpTuple = list_to_tuple(Exp ++ Exp),
    LogTuple = lists:foldl(fun({X, I}, Acc) -> setelement(1 + X, Acc, I) end,
                           list_to_tuple(lists:duplicate(?FIELDSIZE, 0)),
                           lists:zip(Exp, lists:seq(0, ?GROUPSIZE - 1))),
    {ExpTuple, LogTuple}.

-spec exp_list(byte(), [byte()], non_neg_integer()) -> [byte()].
exp_list(_X, Acc, ?GROUPSIZE) -> lists:reverse(Acc);
exp_list(X, Acc, I) ->
    Nxt = case X bsl 1 of
              Y when Y >= ?FIELDSIZE -> Y bxor ?PRIM_POLY;
              Y -> Y
          end,
    exp_list(Nxt, [X | Acc], I + 1).

-spec build_and_cache() -> {tuple(), tuple()}.
build_and_cache() ->
    T = build_tables(),
    persistent_term:put(?TKEY, T),
    T.
