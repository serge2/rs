%%%-------------------------------------------------------------------
%%% @doc Polynomial arithmetic over GF(256).
%%%
%%% A polynomial is a list of coefficients in ascending degree order:
%%% {@code [3, 0, 1]} is 3 + x^2.  The zero polynomial is {@code [0]}.
%%% Polynomials are kept normalised: no trailing (highest degree) zero
%%% coefficients, except the single zero coefficient itself.
%%%
%%% Arithmetic is characteristic 2, so subtraction equals addition and
%%% the formal derivative keeps only odd-degree terms.
%%%
%%% This module is internal to the library; {@link rs} is the API.
%%% @end
%%%-------------------------------------------------------------------
-module(rs_poly).

-on_load(module_init/0).

-export([zero/0,
         is_zero/1,
         trim/1,
         degree/1,
         add/2,
         scale/2,
         mul/2,
         shift/2,
         eval/2,
         eval_desc/2,
         derivative/1,
         generator/1,
         generator_desc/1]).

-export_type([poly/0]).

-type poly() :: [rs_gf:element()].

-define(MAX_GEN, 32).           %% same range rs.erl accepts for Nsym
-define(GKEY, {?MODULE, generators}).

%%--------------------------------------------------------------------
%% api
%%--------------------------------------------------------------------

%% Load-time hook: precompute every generator, one persistent_term
%% entry.  An on_load hook may call functions of its own module, so the
%% builders are plain local functions here.  The hook must return ok:
%% the code server treats any other value as a load failure.
-spec module_init() -> ok.
module_init() ->
    persistent_term:put(?GKEY, build_generators()),
    ok.

-spec zero() -> poly().
zero() -> [0].

-spec is_zero(poly()) -> boolean().
is_zero([0]) -> true;
is_zero(_) -> false.

%% @doc Drop highest-degree zero coefficients.
-spec trim(poly()) -> poly().
trim(P) -> trim_low(lists:reverse(P)).

trim_low([0 | T]) -> trim_low(T);
trim_low([]) -> [0];      %% the zero polynomial is [0], never []
trim_low(L) -> lists:reverse(L).

-spec degree(poly()) -> non_neg_integer().
degree(P) -> length(trim(P)) - 1.

%% @doc Characteristic-2 addition (coefficient-wise XOR, padded).
-spec add(poly(), poly()) -> poly().
add(A, B) -> trim(add_zip(A, B)).

add_zip([], B) -> B;
add_zip(A, []) -> A;
add_zip([A | As], [B | Bs]) -> [A bxor B | add_zip(As, Bs)].

-spec scale(rs_gf:element(), poly()) -> poly().
scale(0, _) -> zero();
scale(K, P) -> trim([rs_gf:mul(K, C) || C <- P]).

%% @doc Polynomial multiplication (schoolbook: degrees here are at most
%% 2*Nsym + a handful, so the quadratic cost is irrelevant).
-spec mul(poly(), poly()) -> poly().
mul(A, B) ->
    case is_zero(A) orelse is_zero(B) of
        true -> zero();
        false ->
            Acc = lists:duplicate(length(A) + length(B) - 1, 0),
            trim(lists:foldl(fun({I, C}, P) ->
                                     add_zip(P, shift(I, scale(C, B)))
                             end,
                             Acc,
                             enumerate(A)))
    end.

enumerate(L) -> lists:zip(lists:seq(0, length(L) - 1), L).

%% @doc Multiply by x^N.
-spec shift(non_neg_integer(), poly()) -> poly().
shift(N, P) -> lists:duplicate(N, 0) ++ P.

%% @doc Horner evaluation of an ascending coefficient list.
-spec eval(poly(), rs_gf:element()) -> rs_gf:element().
eval(P, X) -> eval_desc(lists:reverse(P), X).

%% @doc Horner evaluation of a descending coefficient list, which is
%% how codewords are laid out on the wire (no reverse per syndrome).
-spec eval_desc([rs_gf:element()], rs_gf:element()) -> rs_gf:element().
eval_desc(Ls, X) ->
    lists:foldl(fun(C, Acc) -> rs_gf:add(rs_gf:mul(Acc, X), C) end, 0, Ls).

%% @doc Formal derivative over GF(2^8): the power 2 vanishes, so
%% c_i*x^i contributes c_i*x^(i-1) for odd i only.
-spec derivative(poly()) -> poly().
derivative(P) -> trim(deriv(enumerate(P))).

deriv([]) -> [];
deriv([{I, _C} | T]) when I rem 2 =:= 0 -> deriv(T);
deriv([{_I, C} | T]) -> [C | padskip(T)].

padskip([]) -> [];
padskip([{_I, _C} | T]) -> [0 | deriv(T)].

%% @doc Monic generator g(x) = (x - a^0)(x - a^1)...(x - a^(N-1)), the
%% QR convention (first consecutive root a^0).  All 32 generators are
%% built once when the module is loaded and kept as a single
%% persistent_term tuple, so reading one is an element/2 with no
%% allocation and no cache-miss branch in the encode loop.
-spec generator(1..?MAX_GEN) -> poly().
generator(N) when is_integer(N), N >= 1, N =< ?MAX_GEN ->
    element(N, generators()).

%% @doc Same generator, descending order (leading coefficient first),
%% which is what synthetic division walks through.
-spec generator_desc(1..?MAX_GEN) -> poly().
generator_desc(N) when is_integer(N), N >= 1, N =< ?MAX_GEN ->
    lists:reverse(generator(N)).

%%--------------------------------------------------------------------
%% internals: generator cache
%%--------------------------------------------------------------------

-spec generators() -> tuple().
generators() ->
    try persistent_term:get(?GKEY)
    of G -> G
    catch error:badarg ->
        G = build_generators(),
        persistent_term:put(?GKEY, G),
        G
    end.

-spec build_generators() -> tuple().
build_generators() ->
    list_to_tuple([build_generator(N) || N <- lists:seq(1, ?MAX_GEN)]).

-spec build_generator(1..?MAX_GEN) -> poly().
build_generator(N) ->
    lists:foldl(fun(I, Acc) -> mul(Acc, [rs_gf:alpha(I), 1]) end,
                [1],
                lists:seq(0, N - 1)).
