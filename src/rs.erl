%%%-------------------------------------------------------------------
%%% @doc Reed-Solomon ECC over GF(256) for binary recovery data.
%%%
%%% The code is systematic: a codeword is {@code Data ++ Parity}, so the
%%% payload stays readable (and usable) even without decoding.
%%%
%%% == Conventions (identical to the QR code standard) ==
%%% <ul>
%%%   <li>field GF(256) built with primitive polynomial 0x11d and
%%%       primitive element a = 2 (see {@link rs_gf});</li>
%%%   <li>generator g(x) = (x - a^0)(x - a^1)...(x - a^(Nsym-1)), i.e.
%%%       the first consecutive root is a^0;</li>
%%%   <li>wire order: the symbol at codeword index {@code I} is the
%%%       coefficient of x^(N-1-I), where N is the codeword length.</li>
%%% </ul>
%%%
%%% == Error budget ==
%%% A codeword holds at most {@code 255} symbols; {@code Nsym} is capped
%%% at {@code 32} (the QR range, and plenty for recovery codes).  The
%%% decoder corrects {@code E} errors at unknown positions plus
%%% {@code A} erasures at known positions whenever
%%% {@code 2*E + A =< Nsym}.  Past that budget the decoder reports
%%% {@code {error, uncorrectable}} rather than a block it cannot
%%% justify: a repair that leaves a non-zero syndrome is refused.  What
%%% it cannot refuse is a decode that lands on a different codeword -
%%% there the syndromes are zero, and no decoder can tell the two apart.
%%% The code corrects errors, it does not certify the payload: an
%%% integrity check over the data is what makes a miscorrection visible.
%%%
%%% == Failure model ==
%%% Programmer errors (wrong types, out-of-range Nsym, non-byte symbols,
%%% malformed erasure lists) raise {@code {badarg, Reason}}.  Data
%%% errors (a block that cannot be repaired) are returned as
%%% {@code {error, Reason}} and are part of the normal contract.
%%%
%%% <pre>
%%% 1&gt; Cw = rs:encode(&lt;&lt;"recover me", 1, 2, 3&gt;&gt;, 10).
%%% 2&gt; {ok, Data, []} = rs:decode(Cw, 10).
%%% 3&gt; {ok, Data, [{7, 99, 4}]} = rs:decode(setbyte(Cw, 8, 99), 10).
%%% </pre>
%%% @end
%%%-------------------------------------------------------------------
-module(rs).

-export([encode/2,
         parity/2,
         decode/2,
         decode/3,
         decode_only/2,
         violations/2,
         is_valid/2,
         max_errors/1,
         max_erasures/1]).

-export_type([nsym/0, correction/0, reason/0]).

-define(MAX_NSYM, 32).
-define(MAX_CODEWORDS, 255).
-define(NSYM(N), is_integer(N), (N) >= 1, (N) =< ?MAX_NSYM).

%% Redundancy symbols per block.
-type nsym() :: 1..?MAX_NSYM.
%% {CodewordIndex, ReceivedByte, CorrectedByte}, sorted by index.
-type correction() :: {non_neg_integer(), byte(), byte()}.
%% Data-level failures only; programmer errors raise badarg.
-type reason() :: uncorrectable.

%%--------------------------------------------------------------------
%% api
%%--------------------------------------------------------------------

%% @doc Systematic encoding: returns {@code Data ++ Parity}.  The input
%% type decides the output type (list in, list out; binary in, binary
%% out) so no copy is forced on either side.
-spec encode([byte()], nsym()) -> [byte()];
          (binary(), nsym()) -> binary().
encode(Data, Nsym) when is_binary(Data), ?NSYM(Nsym) ->
    list_to_binary(encode_list(binary_to_list(Data), Nsym));
encode(Data, Nsym) when is_list(Data), ?NSYM(Nsym) ->
    encode_list(Data, Nsym);
encode(_Data, Nsym) when ?NSYM(Nsym) ->
    erlang:error({badarg, payload_must_be_list_or_binary});
encode(_Data, Nsym) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%% @doc Parity symbols only, i.e. the trailing Nsym symbols that
%% {@link encode/2} would append.
-spec parity([byte()], nsym()) -> [byte()];
          (binary(), nsym()) -> binary().
parity(Data, Nsym) when is_binary(Data), ?NSYM(Nsym) ->
    list_to_binary(parity_list(binary_to_list(Data), Nsym));
parity(Data, Nsym) when is_list(Data), ?NSYM(Nsym) ->
    parity_list(Data, Nsym);
parity(_Data, Nsym) when ?NSYM(Nsym) ->
    erlang:error({badarg, payload_must_be_list_or_binary});
parity(_Data, Nsym) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%% @doc Decode a block encoded with Nsym redundancy symbols.
%% Returns the payload plus the list of corrections applied, sorted by
%% codeword index; an empty list means the block was already valid.
-spec decode([byte()], nsym()) -> {ok, [byte()], [correction()]}
                                  | {error, reason()};
          (binary(), nsym()) -> {ok, binary(), [correction()]}
                               | {error, reason()}.
decode(Codeword, Nsym) ->
    decode(Codeword, Nsym, []).

%% @doc Decode with erasures: indices of symbols known to be lost (an
%% erased symbol costs 1 of the Nsym budget instead of 2).
-spec decode([byte()], nsym(), [non_neg_integer()]) ->
    {ok, [byte()], [correction()]} | {error, reason()};
          (binary(), nsym(), [non_neg_integer()]) ->
    {ok, binary(), [correction()]} | {error, reason()}.
decode(Codeword, Nsym, Erasures) when is_binary(Codeword), ?NSYM(Nsym),
                                      is_list(Erasures) ->
    case decode_list(binary_to_list(Codeword), Nsym, Erasures) of
        {ok, Words, Corrections} -> {ok, list_to_binary(Words), Corrections};
        {error, _} = Err -> Err
    end;
decode(Codeword, Nsym, Erasures) when is_list(Codeword), ?NSYM(Nsym),
                                      is_list(Erasures) ->
    decode_list(Codeword, Nsym, Erasures);
decode(Codeword, Nsym, _Erasures) when (is_list(Codeword) orelse
                                        is_binary(Codeword)), ?NSYM(Nsym) ->
    erlang:error({badarg, erasures_must_be_a_list});
decode(_Codeword, Nsym, _Erasures) when ?NSYM(Nsym) ->
    erlang:error({badarg, codeword_must_be_list_or_binary});
decode(_Codeword, Nsym, _Erasures) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%% @doc Payload only, corrections discarded.
-spec decode_only([byte()], nsym()) -> {ok, [byte()]} | {error, reason()};
          (binary(), nsym()) -> {ok, binary()} | {error, reason()}.
decode_only(Codeword, Nsym) ->
    case decode(Codeword, Nsym, []) of
        {ok, Data, _Corrections} -> {ok, Data};
        {error, Reason} -> {error, Reason}
    end.

%% @doc Count of non-zero syndromes: 0 means "this is a valid
%% codeword".  A cheap integrity check that repairs nothing.
-spec violations([byte()] | binary(), nsym()) -> non_neg_integer().
violations(Codeword, Nsym) when ?NSYM(Nsym) ->
    length([S || S <- syndromes(as_words(Codeword, Nsym), Nsym), S =/= 0]);
violations(_Codeword, Nsym) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%% @doc Is this a valid codeword?  Stops at the first non-zero syndrome,
%% so a damaged block costs one evaluation instead of Nsym.  Decoding
%% answers the same question on the way, and this function repairs
%% nothing.
-spec is_valid([byte()] | binary(), nsym()) -> boolean().
is_valid(Codeword, Nsym) when ?NSYM(Nsym) ->
    syndromes_zero(as_words(Codeword, Nsym), Nsym);
is_valid(_Codeword, Nsym) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%% @doc Errors guaranteed correctable with Nsym symbols.
-spec max_errors(nsym()) -> non_neg_integer().
max_errors(Nsym) when ?NSYM(Nsym) -> Nsym div 2;
max_errors(Nsym) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%% @doc Erasures guaranteed correctable with Nsym symbols.
-spec max_erasures(nsym()) -> pos_integer().
max_erasures(Nsym) when ?NSYM(Nsym) -> Nsym;
max_erasures(Nsym) ->
    erlang:error({badarg, {nsym_out_of_range, Nsym, 1, ?MAX_NSYM}}).

%%--------------------------------------------------------------------
%% internals: input validation
%%--------------------------------------------------------------------

%% Byte list in, byte list out: the single internal representation.
%% is_list/1 accepts a list ending in a non-list, so the walk below is
%% what makes a tail like [1, 2 | 3] a badarg instead of a crash deeper
%% in the codec.  Checking the shape and the byte range in the same
%% walk keeps the rule free: it costs less than the lists:all/2 it
%% replaces.
to_words(L) when is_list(L) ->
    case check_words(L) of
        ok -> L;
        improper -> erlang:error({badarg, improper_list});
        bad -> erlang:error({badarg, non_byte_symbol})
    end;
to_words(B) when is_binary(B) ->
    binary_to_list(B);
to_words(_X) ->
    erlang:error({badarg, codeword_must_be_list_or_binary}).

check_words([D | T]) when is_integer(D), D >= 0, D =< 255 -> check_words(T);
check_words([]) -> ok;
check_words([_ | _]) -> bad;
check_words(_) -> improper.


%% Words of a block that stands as a whole: same shape rules as the
%% codec applies, so an integrity check never accepts a block the
%% decoder would refuse.
as_words(Codeword, Nsym) ->
    Words = to_words(Codeword),
    check_block(length(Words), length(Words) - Nsym, Nsym),
    Words.

%% Block geometry check: raises badarg, because asking for a block
%% larger than the field allows is a programming mistake, not data.
check_block(N, _K, Nsym) when N > ?MAX_CODEWORDS ->
    erlang:error({badarg, {block_too_long, N, ?MAX_CODEWORDS, Nsym}});
check_block(_N, K, _Nsym) when K < 1 ->
    erlang:error({badarg, empty_payload});
check_block(_N, _K, _Nsym) ->
    ok.

%% Erasure list sanity: also badarg, the caller describes the block.
%% The count walk doubles as the proper-list test, so no extra pass.
check_erasures(Erasures, N, Nsym) ->
    case count_words(Erasures, 0) of
        improper -> erlang:error({badarg, improper_list});
        V when V > Nsym -> erlang:error({badarg, {too_many_erasures, V, Nsym}});
        _V -> check_erasures(Erasures, N)
    end.

count_words([_ | T], Acc) -> count_words(T, Acc + 1);
count_words([], Acc) -> Acc;
count_words(_, _Acc) -> improper.

check_erasures(Erasures, N) ->
    Bad = [I || I <- Erasures, not (is_integer(I) andalso I >= 0 andalso I < N)],
    Dups = dups(lists:sort(Erasures)),
    case {Bad, Dups} of
        {[], []} -> ok;
        {[I | _], _} -> erlang:error({badarg, {erasure_out_of_range, I, N}});
        {_, [I | _]} -> erlang:error({badarg, {duplicate_erasure, I}})
    end.

%%--------------------------------------------------------------------
%% internals: list based core
%%--------------------------------------------------------------------

encode_list(Data, Nsym) ->
    Words = to_words(Data),
    check_block(length(Words) + Nsym, length(Words), Nsym),
    Words ++ parity_words(Words, Nsym).

parity_list(Data, Nsym) ->
    Words = to_words(Data),
    check_block(length(Words) + Nsym, length(Words), Nsym),
    parity_words(Words, Nsym).

decode_list(Codeword, Nsym, Erasures) ->
    Words = to_words(Codeword),
    N = length(Words),
    K = N - Nsym,
    check_block(N, K, Nsym),
    check_erasures(Erasures, N, Nsym),
    case decode_words(Words, Nsym, lists:usort(Erasures)) of
        {ok, Fixed, Corrections} ->
            {ok, lists:sublist(Fixed, K), lists:sort(Corrections)};
        {error, Reason} ->
            {error, Reason}
    end.

%%--------------------------------------------------------------------
%% encoding
%%--------------------------------------------------------------------

-spec parity_words([byte()], pos_integer()) -> [byte()].
parity_words(Data, Nsym) ->
    %% data*x^Nsym divided by g(x), taken as a linear feedback shift
    %% register instead of long division over the whole block: only the
    %% Nsym remainder cells are carried, never the K + Nsym symbols.
    %% The register is a list, and the next state is built from it in a
    %% single pass: one new cell per register cell.
    Mul = rs_gf:mul_fun(),
    G = monic_tail(rs_poly:generator_desc(Nsym)),
    lists:foldl(fun(D, R) -> lfsr_step(R, G, D, Mul) end,
                lists:duplicate(Nsym, 0),
                Data).

%% The generator is monic; the x^Nsym coefficient is the feedback itself.
monic_tail([1 | T]) -> T.

%% new[i] = R[i+1] bxor F*g_i with F = R[1] bxor D; the cell that falls
%% out of the register contributes zero, which is the last clause.
lfsr_step([R1 | Rest], Gs, D, Mul) ->
    lfsr_shift(Rest, Gs, R1 bxor D, Mul).

lfsr_shift([R | Rs], [G | Gs], F, Mul) ->
    [R bxor Mul(F, G) | lfsr_shift(Rs, Gs, F, Mul)];
lfsr_shift([], [G], F, Mul) ->
    [Mul(F, G)].

%%--------------------------------------------------------------------
%% decoding
%%--------------------------------------------------------------------

-spec decode_words([byte()], pos_integer(), [non_neg_integer()]) ->
    {ok, [byte()], [correction()]} | {error, reason()}.
decode_words(Words, Nsym, Erasures) ->
    S = syndromes(Words, Nsym),
    case lists:any(fun(X) -> X =/= 0 end, S) of
        false ->
            {ok, Words, []};
        true ->
            Lera = erasure_locator(Erasures, length(Words)),
            V = length(Erasures),
            %% Modified syndromes: dropping the V lowest coefficients of
            %% S(x)*Lambda_era(x) removes the erasure contributions and
            %% leaves a sequence generated by the error locator alone.
            %% rs_poly:mul trims high zero coefficients, but Berlekamp-
            %% Massey needs the *whole* Nsym-V syndrome window: a trailing
            %% zero is a real (informative) syndrome, and dropping it costs
            %% the locator exactly at the 2*errors = Nsym boundary.  Hence
            %% the zero padding before the slice.
            Sm = lists:sublist(rs_poly:mul(S, Lera) ++ lists:duplicate(Nsym, 0),
                               V + 1, Nsym - V),
            Lam = rs_poly:trim(rs_poly:mul(Lera, berlekamp_massey(Sm))),
            %% The locator degree is bounded by the syndrome window it
            %% was built from: deg(BM(Sm)) =< Nsym - V and deg(Lera) = V,
            %% so it can never exceed Nsym and there is nothing to guard.
            apply_corrections(Words, S, Lam, rs_poly:degree(Lam), Nsym)
    end.

%% One root at a time, quitting as soon as a syndrome is non-zero.
syndromes_zero(_Words, 0) -> true;
syndromes_zero(Words, Nsym) ->
    case horner(Words, rs_gf:alpha(Nsym - 1), 0, rs_gf:mul_fun()) of
        0 -> syndromes_zero(Words, Nsym - 1);
        _ -> false
    end.

-spec syndromes([byte()], pos_integer()) -> rs_poly:poly().
syndromes(Words, Nsym) ->
    Mul = rs_gf:mul_fun(),
    [horner(Words, rs_gf:alpha(J), 0, Mul) || J <- lists:seq(0, Nsym - 1)].

%% Horner's rule for the descending coefficient order; the multiplication
%% closure keeps the table lookup out of the inner loop.
horner([D | T], X, Acc, Mul) ->
    horner(T, X, Mul(Acc, X) bxor D, Mul);
horner([], _X, Acc, _Mul) ->
    Acc.

-spec erasure_locator([non_neg_integer()], pos_integer()) -> rs_poly:poly().
erasure_locator([], _N) -> [1];
erasure_locator([I | T], N) ->
    %% Index I is the coefficient of x^(N-1-I), hence locator a^(N-1-I).
    rs_poly:mul(erasure_locator(T, N), [1, rs_gf:alpha(N - 1 - I)]).

%% Berlekamp-Massey: the shortest LFSR producing the (modified) syndrome
%% sequence.  State: C = current connection polynomial, B = copy of C
%% taken at the last length change, L = current length, M = shift since
%% then, Dprev = discrepancy recorded at that update.
-spec berlekamp_massey(rs_poly:poly()) -> rs_poly:poly().
berlekamp_massey(S) ->
    #{c := C, l := L} = lists:foldl(fun(K, Acc) -> bm_step(K, S, Acc) end,
                                    #{c => [1], b => [1], l => 0, m => 1,
                                      dprev => 1},
                                    lists:seq(0, length(S) - 1)),
    rs_poly:trim(lists:sublist(C, L + 1)).

bm_step(K, S, #{c := C, b := B, l := L, m := M, dprev := Dprev} = Acc) ->
    case discrepancy(K, S, C) of
        0 ->
            Acc#{m := M + 1};
        D ->
            C1 = rs_poly:add(C,
                             rs_poly:shift(M,
                                           rs_poly:scale(rs_gf:divide(D, Dprev), B))),
            case 2 * L =< K of
                true -> Acc#{c := C1, b := C, l := K + 1 - L, m := 1, dprev := D};
                false -> Acc#{c := C1, m := M + 1}
            end
    end.

%% Sum over *every* stored coefficient of C, not only the first L: after an
%% update that leaves L unchanged, C can still carry non-zero coefficients
%% past the current register length, and dropping them is exactly how the
%% locator gets lost at the 2*errors = Nsym boundary.
-spec discrepancy(non_neg_integer(), rs_poly:poly(), rs_poly:poly()) ->
    rs_gf:element().
discrepancy(K, S, C) ->
    Cs = tl_or_empty(C),
    Len = min(length(Cs), K),        %% keeps S_(K-i) inside the sequence
    Ss = lists:reverse(lists:sublist(S, K - Len + 1, Len)),
    %% The two slices have equal length by construction, which is what
    %% lists:zip/2 requires on OTP 26 (it fails instead of truncating).
    lists:foldl(fun({A, B}, Acc) -> rs_gf:add(Acc, rs_gf:mul(A, B)) end,
                lists:nth(1 + K, S),
                lists:zip(lists:sublist(Cs, Len), Ss)).

tl_or_empty([]) -> [];
tl_or_empty([_ | T]) -> T.

dups([A, A | T]) -> [A | dups([A | T])];
dups([_ | T]) -> dups(T);
dups([]) -> [].

-spec apply_corrections([byte()], rs_poly:poly(), rs_poly:poly(),
                        non_neg_integer(), pos_integer()) ->
    {ok, [byte()], [correction()]} | {error, reason()}.
apply_corrections(_Words, _S, _Lam, 0, _Nsym) ->
    %% Non-zero syndromes but an all-one locator: no error pattern of
    %% this code explains the received word.
    {error, uncorrectable};
apply_corrections(Words, S, Lam, Errata, Nsym) ->
    N = length(Words),
    Omega = lists:sublist(rs_poly:mul(S, Lam), Nsym),
    DLam = rs_poly:derivative(Lam),
    Roots = find_roots(Lam, N),
    case length(Roots) of
        Errata ->
            {T, Corrections, Mags} =
                lists:foldl(fun({P, X, Xi}, {AccT, AccC, AccM}) ->
                                    correct_at(AccT, AccC, AccM, P, X, Xi, N, Omega, DLam)
                            end,
                            {list_to_tuple(Words), [], []},
                            Roots),
            %% A locator of the right degree with all roots inside the
            %% block is not proof of being the right one: past the
            %% correction budget the decoder can land on a polynomial
            %% that explains none of the actual errors.  The repaired
            %% block decides, and checking it costs one multiplication
            %% per correction per syndrome instead of a fresh pass over
            %% the whole word.
            case syndromes_cleared(S, Mags, rs_gf:mul_fun()) of
                true -> {ok, tuple_to_list(T), Corrections};
                false -> {error, uncorrectable}
            end;
        _ ->
            %% Fewer roots than the locator degree: the word is further
            %% than t symbols from every codeword.  Refuse, do not guess.
            {error, uncorrectable}
    end.

%% Syndromes of the repaired word, taken from the syndromes of the
%% received one.  A correction of Mag at locator X shifts syndrome J by
%% Mag * X^J, so the residue of a wrong locator is cheap to spot.
syndromes_cleared(S, Mags, Mul) ->
    lists:all(fun(X) -> X =:= 0 end,
              lists:foldl(fun({X, Mag}, Acc) -> add_shift(Acc, X, Mag, 1, Mul) end,
                          S,
                          Mags)).

add_shift([], _X, _Mag, _Power, _Mul) -> [];
add_shift([S | T], X, Mag, Power, Mul) ->
    [S bxor Mul(Mag, Power) | add_shift(T, X, Mag, Mul(Power, X), Mul)].

%% Chien search: the locator is evaluated at a^-P for every position,
%% with a^P and a^-P kept current by one multiplication per step, and
%% the polynomial evaluated by Horner over the descending coefficient
%% order.  Returns {Position, a^P, a^-P} for the positions that are roots.
-spec find_roots(rs_poly:poly(), pos_integer()) ->
    [{non_neg_integer(), rs_gf:element(), rs_gf:element()}].
find_roots(Lam, N) ->
    Mul = rs_gf:mul_fun(),
    Desc = lists:reverse(rs_poly:trim(Lam)),
    A = rs_gf:alpha(1),
    AInv = rs_gf:inv(A),
    roots(lists:seq(0, N - 1), 1, 1, A, AInv, Desc, Mul, []).

roots([], _X, _Xi, _A, _AInv, _Desc, _Mul, Acc) -> lists:reverse(Acc);
roots([P | Ps], X, Xi, A, AInv, Desc, Mul, Acc) ->
    Acc2 = case eval_desc(Desc, Xi, 0, Mul) of
               0 -> [{P, X, Xi} | Acc];
               _ -> Acc
           end,
    roots(Ps, Mul(X, A), Mul(Xi, AInv), A, AInv, Desc, Mul, Acc2).

%% Horner over a descending coefficient list; the multiplication closure
%% keeps the table lookup out of the position loop.
eval_desc([C | T], X, Acc, Mul) ->
    eval_desc(T, X, Mul(Acc, X) bxor C, Mul);
eval_desc([], _X, Acc, _Mul) ->
    Acc.

%% Forney's formula, first consecutive root b = 0:
%% magnitude = X * Omega(X^-1) / Lambda'(X^-1).
correct_at(T, Cs, Ms, P, X, Xi, N, Omega, DLam) ->
    case rs_poly:eval(DLam, Xi) of
        0 ->
            %% Cannot happen for a simple root; defensive, keeps the
            %% decoder total instead of crashing on a corrupt block.
            {T, Cs, Ms};
        Den ->
            Mag = rs_gf:mul(rs_gf:mul(X, rs_poly:eval(Omega, Xi)), rs_gf:inv(Den)),
            I = N - 1 - P,
            Old = element(1 + I, T),
            New = Old bxor Mag,
            {setelement(1 + I, T, New), [{I, Old, New} | Cs], [{X, Mag} | Ms]}
    end.
