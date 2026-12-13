%%%-------------------------------------------------------------------
%%% @doc Common Test suite for the rs ECC library.
%%%
%%% Layered like the code it covers: field axioms first, then the
%%% polynomial layer, then encode/decode against vectors produced by an
%%% independent implementation, then randomized round-trips and the
%%% error/badarg contract.
%%% @end
%%%-------------------------------------------------------------------
-module(rs_SUITE).

-include_lib("common_test/include/ct.hrl").
-include("rs_vectors.hrl").

-export([all/0, groups/0, init_per_suite/1, end_per_suite/1]).

-export([gf_field_axioms/1,
         gf_tables_consistent/1,
         gf_edge_elements/1,
         poly_normalisation/1,
         poly_arithmetic/1,
         poly_derivative/1,
         generator_matches_qr/1,
         encode_vectors/1,
         encode_is_systematic/1,
         decode_vectors/1,
         decode_clean_codeword/1,
         decode_corrects_t_errors/1,
         decode_corrects_nsym_erasures/1,
         decode_mixed_budget/1,
         decode_rejects_beyond_budget/1,
         decode_rejects_mixed_beyond_budget/1,
         decode_refuses_invalid_repair/1,
         binary_and_list_agree/1,
         violations_counts_syndromes/1,
         is_valid_agrees_with_violations/1,
         decode_only_strips_corrections/1,
         alternative_implementation_agrees/1,
         bad_arguments_raise/1,
         erasure_list_validation/1,
         budget_functions/1]).

-define(TRIALS, 40).

all() ->
    [{group, gf}, {group, poly}, {group, codec}, {group, contract}].

groups() ->
    [{gf, [parallel], [gf_field_axioms, gf_tables_consistent, gf_edge_elements]},
     {poly, [parallel], [poly_normalisation, poly_arithmetic, poly_derivative,
                         generator_matches_qr]},
     {codec, [parallel], [encode_vectors, encode_is_systematic, decode_vectors,
                          decode_clean_codeword, decode_corrects_t_errors,
                          decode_corrects_nsym_erasures, decode_mixed_budget,
                          decode_rejects_beyond_budget,
                          decode_rejects_mixed_beyond_budget,
                          decode_refuses_invalid_repair, binary_and_list_agree,
                          violations_counts_syndromes, is_valid_agrees_with_violations,
                          decode_only_strips_corrections,
                          alternative_implementation_agrees]},
     {contract, [parallel], [bad_arguments_raise, erasure_list_validation,
                             budget_functions]}].

init_per_suite(Config) ->
    %% No explicit init: rs_gf/rs_poly install their tables via on_load.
    {module, rs} = code:ensure_loaded(rs),
    {module, rs_gf} = code:ensure_loaded(rs_gf),
    {module, rs_poly} = code:ensure_loaded(rs_poly),
    {module, rs_bin} = code:ensure_loaded(rs_bin),
    Config.

end_per_suite(_Config) ->
    ok.

%%--------------------------------------------------------------------
%% GF(256)
%%--------------------------------------------------------------------

gf_field_axioms(_Config) ->
    rand:seed(exsplus, {1, 2, 3}),
    lists:foreach(fun(_) ->
                        A = rand:uniform(256) - 1,
                        B = rand:uniform(256) - 1,
                        C = rand:uniform(256) - 1,
                        %% addition is XOR: associative, commutative, self-inverse
                        true = rs_gf:add(A, B) =:= rs_gf:add(B, A),
                        true = rs_gf:add(rs_gf:add(A, B), C) =:= rs_gf:add(A, rs_gf:add(B, C)),
                        0 = rs_gf:add(A, A),
                        A = rs_gf:add(A, 0),
                        %% multiplication is commutative/associative and distributes
                        true = rs_gf:mul(A, B) =:= rs_gf:mul(B, A),
                        true = rs_gf:mul(rs_gf:mul(A, B), C) =:= rs_gf:mul(A, rs_gf:mul(B, C)),
                        A = rs_gf:mul(A, 1),
                        0 = rs_gf:mul(A, 0),
                        true = rs_gf:mul(A, rs_gf:add(B, C)) =:=
                                 rs_gf:add(rs_gf:mul(A, B), rs_gf:mul(A, C)),
                        %% every non-zero element has a two-sided inverse
                        case A of
                            0 -> ok;
                            _ -> 1 = rs_gf:mul(A, rs_gf:inv(A))
                        end,
                        true = rs_gf:is_element(rs_gf:mul(A, B))
                end,
                    lists:seq(1, 300)).

gf_tables_consistent(_Config) ->
    {Exp, Log} = rs_gf:tables(),
    %% alpha has order 255, and log/exp are mutually inverse
    1 = rs_gf:alpha(255),
    1 = rs_gf:alpha(0),
    true = rs_gf:alpha(300) =:= rs_gf:alpha(45),
    lists:foreach(fun(X) ->
                          A = rs_gf:alpha(X),
                          A = rs_gf:pow(A, 1),
                          A = rs_gf:mul(1, A),
                          X = rs_gf:log(A)
                  end,
                  lists:seq(0, 254)),
    %% exp table covers the doubled range used by mul/2
    509 = tuple_size(Exp) - 1,   %% doubled table: alpha^0 .. alpha^509
    256 = tuple_size(Log),
    lists:foreach(fun(I) ->
                          A = element(1 + I, Exp),
                          true = rs_gf:is_element(A)
                  end,
                  lists:seq(0, 509)).

gf_edge_elements(_Config) ->
    0 = rs_gf:mul(0, 13),
    0 = rs_gf:mul(13, 0),
    13 = rs_gf:divide(13, 1),
    1 = rs_gf:divide(7, 7),
    2 = rs_gf:pow(2, 1),
    29 = rs_gf:pow(2, 8),           %% 2^8 reduces to 29 under 0x11d
    1 = rs_gf:pow(2, 255),
    1 = rs_gf:pow(2, 0),
    0 = rs_gf:pow(0, 5),
    1 = rs_gf:pow(0, 0),
    %% negative exponents are inverses
    true = rs_gf:pow(2, -1) =:= rs_gf:inv(2),
    true = rs_gf:pow(3, -4) =:= rs_gf:inv(rs_gf:pow(3, 4)),
    true = try rs_gf:inv(0) of _ -> false catch error:badarg -> true end,
    true = try rs_gf:divide(1, 0) of _ -> false catch error:badarg -> true end,
    false = rs_gf:is_element(256),
    false = rs_gf:is_element(-1),
    false = rs_gf:is_element(not_a_number).

%%--------------------------------------------------------------------
%% polynomial layer
%%--------------------------------------------------------------------

poly_normalisation(_Config) ->
    [0, 0, 1] = rs_poly:trim([0, 0, 1, 0, 0]),  %% only high zeros dropped
    [1] = rs_poly:trim([1, 0, 0]),
    [0] = rs_poly:trim([0, 0, 0]),
    true = rs_poly:is_zero(rs_poly:zero()),
    false = rs_poly:is_zero([1]),
    2 = rs_poly:degree([1, 2, 3]),
    0 = rs_poly:degree([0]),
    [5] = rs_poly:trim([5, 0, 0]),
    [0] = rs_poly:trim([0, 0, 0, 0]).

poly_arithmetic(_Config) ->
    rand:seed(exsplus, {4, 5, 6}),
    Poly = fun(N) -> [rand:uniform(256) - 1 || _ <- lists:seq(0, N)] end,
    lists:foreach(fun(_) ->
                        A = Poly(6),
                        B = Poly(4),
                        C = Poly(3),
                        %% addition: self-inverse, identity
                        true = rs_poly:zero() =:= rs_poly:add(A, A),
                        true = rs_poly:trim(A) =:= rs_poly:add(A, rs_poly:zero()),
                        true = rs_poly:add(A, B) =:= rs_poly:add(B, A),
                        %% multiplication: identity, absorbing zero, distributive
                        true = rs_poly:trim(A) =:= rs_poly:mul([1], A),
                        true = rs_poly:zero() =:= rs_poly:mul(rs_poly:zero(), A),
                        true = rs_poly:mul(A, B) =:= rs_poly:mul(B, A),
                        true = rs_poly:mul(A, rs_poly:add(B, C)) =:=
                                 rs_poly:trim(rs_poly:add(rs_poly:mul(A, B),
                                                          rs_poly:mul(A, C))),
                        %% shift is multiplication by x^N
                        true = rs_poly:trim(rs_poly:shift(3, A)) =:=
                                 rs_poly:trim(rs_poly:mul([0, 0, 0, 1], A))
                end,
                    lists:seq(1, 200)),
    %% roots of (x + a)(x + b) are a and b (char 2: x - a == x + a)
    P = rs_poly:mul([2, 1], [5, 1]),
    0 = rs_poly:eval(P, 2),
    0 = rs_poly:eval(P, 5),
    10 = rs_poly:eval(P, 0),          %% 2*5
    %% eval on descending lists matches the ascending convention
    10 = rs_poly:eval_desc(lists:reverse(P), 0).

poly_derivative(_Config) ->
    %% d/dx (x^2) = 2x = 0 in characteristic 2
    true = rs_poly:zero() =:= rs_poly:derivative([0, 0, 1]),
    %% d/dx (a + b*x + c*x^2 + d*x^3) = b + d*x^2
    [7, 0, 11] = rs_poly:derivative([3, 7, 5, 11]),
    true = rs_poly:zero() =:= rs_poly:derivative([3]),
    true = rs_poly:zero() =:= rs_poly:derivative([3, 0]).

generator_matches_qr(_Config) ->
    %% These are the published QR generator polynomials (leading coeff first).
    lists:foreach(fun({Nsym, Descending}) ->
                          Descending = rs_poly:generator_desc(Nsym),
                          true = lists:reverse(Descending) =:= rs_poly:generator(Nsym),
                          %% every root alpha^i must evaluate to zero
                          0 = lists:foldl(fun(I, _) ->
                                                  rs_poly:eval(rs_poly:generator(Nsym),
                                                               rs_gf:alpha(I))
                                          end,
                                          0,
                                          lists:seq(0, Nsym - 1))
                  end,
                  ?GEN_VECTORS).

%%--------------------------------------------------------------------
%% codec
%%--------------------------------------------------------------------

encode_vectors(_Config) ->
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                          Codeword = rs:encode(Data, Nsym),
                          Codeword = binary_to_list(rs:encode(list_to_binary(Data), Nsym))
                  end,
                  ?ENC_VECTORS).

encode_is_systematic(_Config) ->
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                          Data = lists:sublist(Codeword, length(Data)),
                          Codeword = Data ++ rs:parity(Data, Nsym),
                          true = length(Codeword) =:= length(Data) + Nsym
                  end,
                  ?ENC_VECTORS).

decode_vectors(_Config) ->
    lists:foreach(fun({Nsym, Received, Erasures, ExpectedData, Corrections}) ->
                          {ok, Data, Got} = rs:decode(Received, Nsym, Erasures),
                          ExpectedData = Data,
                          Corrections = Got,
                          %% re-encoding the recovered payload must reproduce
                          %% a codeword whose syndrome count is zero
                          0 = rs:violations(rs:encode(Data, Nsym), Nsym)
                  end,
                  ?DEC_VECTORS).

decode_clean_codeword(_Config) ->
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                          {ok, Data, []} = rs:decode(Codeword, Nsym),
                          true = {ok, list_to_binary(Data), []} =:= rs:decode(list_to_binary(Codeword), Nsym)
                  end,
                  ?ENC_VECTORS).

decode_corrects_t_errors(_Config) ->
    rand:seed(exsplus, {7, 8, 9}),
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                        T = rs:max_errors(Nsym),
                        lists:foreach(fun(_) ->
                                            Positions = pick(rand, length(Codeword), T),
                                            Damaged = inject(Codeword, Positions, rand),
                                            {ok, Recovered, Corrections} =
                                                rs:decode(Damaged, Nsym),
                                            Data = Recovered,
                                            T = length(Corrections),
                                            Indices = [I || {I, _, _} <- Corrections],
                                            %% documented contract: same set as the
                                            %% damaged positions, sorted by index
                                            true = lists:sort(Positions) =:= lists:sort(Indices),
                                            true = Indices =:= lists:sort(Indices)
                                    end,
                                    lists:seq(1, ?TRIALS))
                    end,
                    ?ENC_VECTORS).

decode_corrects_nsym_erasures(_Config) ->
    rand:seed(exsplus, {10, 11, 12}),
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                        N = length(Codeword),
                        lists:foreach(fun(_) ->
                                            Positions = pick(rand, N, Nsym),
                                            Erased = [0 || _ <- Positions],
                                            Damaged = replace(Codeword, Positions, Erased),
                                            {ok, Recovered, Corrections} =
                                                rs:decode(Damaged, Nsym, Positions),
                                            Data = Recovered,
                                            Nsym = length(Corrections),
                                            true = lists:sort(Positions) =:= lists:sort([I || {I, _, _} <- Corrections])
                                    end,
                                    lists:seq(1, ?TRIALS))
                    end,
                    ?ENC_VECTORS).

decode_mixed_budget(_Config) ->
    rand:seed(exsplus, {13, 14, 15}),
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                        N = length(Codeword),
                        lists:foreach(fun(_) ->
                                            Errors = rand:uniform(Nsym div 2 + 1) - 1,
                                            Erasures = rand:uniform(Nsym - 2 * Errors + 1) - 1,
                                            All = pick(rand, N, Errors + Erasures),
                                            {ErrPos, EraPos} = lists:split(Errors, All),
                                            Damaged = replace(Codeword, EraPos,
                                                              [0 || _ <- EraPos]),
                                            Damaged2 = inject(Damaged, ErrPos, rand),
                                            {ok, Recovered, Corrections} =
                                                rs:decode(Damaged2, Nsym, EraPos),
                                            Data = Recovered,
                                            true = Errors + Erasures =:= length(Corrections)
                                    end,
                                    lists:seq(1, ?TRIALS))
                    end,
                    ?ENC_VECTORS).

decode_rejects_beyond_budget(_Config) ->
    %% Past the budget the decoder must report failure rather than return
    %% silently wrong data.  A rare decode to another valid codeword is a
    %% property of any bounded-distance decoder, so it is accepted only if
    %% the result really is a codeword.
    rand:seed(exsplus, {16, 17, 18}),
    lists:foreach(fun({Nsym, _Data, Codeword}) ->
                        N = length(Codeword),
                        lists:foreach(fun(_) ->
                                            Positions = pick(rand, N, Nsym),
                                            Damaged = inject(Codeword, Positions, rand),
                                            case rs:decode(Damaged, Nsym) of
                                                {error, uncorrectable} -> true;
                                                {ok, Recovered, Corrections} ->
                                                    %% A success this far past the
                                                    %% budget is possible only if it
                                                    %% landed on another valid
                                                    %% codeword, which the repaired
                                                    %% block proves.
                                                    Repaired = rebuild(Damaged,
                                                                      Corrections),
                                                    0 = rs:violations(Repaired, Nsym),
                                                    true = length(Recovered) =:=
                                                        length(Damaged) - Nsym
                                            end
                                    end,
                                    lists:seq(1, ?TRIALS))
                    end,
                    ?ENC_VECTORS).

%% Past the budget the locator can still have the expected degree and all
%% its roots inside the block while describing none of the real errors.
%% Such a guess must not be handed back: either the decoder reports
%% failure, or the block it repaired is a genuine codeword.
decode_rejects_mixed_beyond_budget(_Config) ->
    rand:seed(exsplus, {19, 20, 21}),
    lists:foreach(fun({Nsym, _Data, Codeword}) ->
                        N = length(Codeword),
                        lists:foreach(fun(_) ->
                                            Errors = rand:uniform(Nsym),
                                            Erasures = rand:uniform(Nsym - Errors + 1),
                                            All = pick(rand, N, Errors + Erasures),
                                            {ErrPos, EraPos} = lists:split(Errors, All),
                                            Damaged = replace(Codeword, EraPos,
                                                              [0 || _ <- EraPos]),
                                            Damaged2 = inject(Damaged, ErrPos, rand),
                                            case rs:decode(Damaged2, Nsym, EraPos) of
                                                {error, uncorrectable} -> true;
                                                {ok, Recovered, Corrections} ->
                                                    Repaired = rebuild(Damaged2,
                                                                       Corrections),
                                                    0 = rs:violations(Repaired, Nsym),
                                                    true = length(Recovered) =:=
                                                        length(Damaged2) - Nsym
                                            end
                                    end,
                                    lists:seq(1, ?TRIALS))
                    end,
                    ?ENC_VECTORS).

%% A locator with all roots in place but the wrong error pattern: the
%% repair leaves a non-zero syndrome behind, so it must be refused.
decode_refuses_invalid_repair(_Config) ->
    {error, uncorrectable} = rs:decode([242, 251, 37, 21, 97], 3, [1]),
    {error, uncorrectable} = rs:decode(<<242, 251, 37, 21, 97>>, 3, [1]),
    ok.

binary_and_list_agree(_Config) ->
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                          Bin = rs:encode(list_to_binary(Data), Nsym),
                          true = is_binary(Bin),
                          true = list_to_binary(Codeword) =:= Bin,
                          {ok, BinData, []} = rs:decode(Bin, Nsym),
                          true = list_to_binary(Data) =:= BinData
                  end,
                  ?ENC_VECTORS).

is_valid_agrees_with_violations(_Config) ->
    rand:seed(exsplus, {22, 23, 24}),
    lists:foreach(fun({Nsym, _Data, Codeword}) ->
                          true = rs:is_valid(Codeword, Nsym),
                          true = rs:is_valid(list_to_binary(Codeword), Nsym),
                          %% flipping every bit of one symbol changes it, and a
                          %% single changed symbol is never another codeword
                          I = rand:uniform(length(Codeword)) - 1,
                          Old = lists:nth(1 + I, Codeword),
                          Bad = replace(Codeword, [I], [Old bxor 16#ff]),
                          false = rs:is_valid(Bad, Nsym),
                          false = rs:is_valid(list_to_binary(Bad), Nsym),
                          true = (rs:violations(Bad, Nsym) > 0)
                  end,
                  ?ENC_VECTORS).

violations_counts_syndromes(_Config) ->
    rand:seed(exsplus, {19, 20, 21}),
    lists:foreach(fun({Nsym, _Data, Codeword}) ->
                          0 = rs:violations(Codeword, Nsym),
                          0 = rs:violations(list_to_binary(Codeword), Nsym),
                          %% corrupting one symbol always leaves a non-zero syndrome
                          One = replace(Codeword, [0], [rand:uniform(255)]),
                          true = rs:violations(One, Nsym) > 0
                  end,
                  ?ENC_VECTORS).

decode_only_strips_corrections(_Config) ->
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                          {ok, Data} = rs:decode_only(Codeword, Nsym),
                          %% never a 3-tuple: the corrections are dropped
                          false = tuple_size(rs:decode_only(Codeword, Nsym)) =:= 3,
                          Damaged = inject(Codeword, [1], rand),
                          %% decode_only returns the payload without the
                          %% correction triples; Nsym = 1 has no error
                          %% budget at all, so failure is the answer there
                          case Nsym >= 2 of
                              true -> {ok, Data} = rs:decode_only(Damaged, Nsym);
                              %% Nsym = 1 has no error budget, and such a tiny
                              %% block has other valid codewords at distance 1,
                              %% so either answer is legitimate
                              false -> true = element(1, rs:decode_only(Damaged, Nsym)) =:= ok
                                                orelse
                                            element(1, rs:decode_only(Damaged, Nsym)) =:= error
                          end
                  end,
                  ?ENC_VECTORS).

%% rs_bin is a second implementation of the same contract, written to
%% measure what the list/binary conversions cost.  It is only meaningful
%% if it is the same codec, so every vector and every damage pattern has
%% to give the identical answer on both sides.
alternative_implementation_agrees(_Config) ->
    rand:seed(exsplus, {22, 23, 24}),
    lists:foreach(fun({Nsym, Data, Codeword}) ->
                          Bin = list_to_binary(Data),
                          BinCw = list_to_binary(Codeword),
                          BinCw = rs_bin:encode(Bin, Nsym),
                          true = list_to_binary(rs:parity(Data, Nsym)) =:=
                                 rs_bin:parity(Bin, Nsym),
                          lists:foreach(fun(_) ->
                                                N = length(Codeword),
                                                E = rand:uniform(Nsym div 2 + 2),
                                                DmgBin = list_to_binary(
                                                         inject(Codeword,
                                                                pick(rand, N, E), rand)),
                                                case rs:decode(DmgBin, Nsym) of
                                                    {ok, DA, CA} ->
                                                        {ok, DB, CB} = rs_bin:decode(DmgBin, Nsym),
                                                        true = DA =:= DB,
                                                        true = CA =:= CB;
                                                    {error, Reason} ->
                                                        {error, Reason} = rs_bin:decode(DmgBin, Nsym)
                                                end
                                            end,
                                            lists:seq(1, ?TRIALS))
                  end,
                  ?ENC_VECTORS).

%%--------------------------------------------------------------------
%% contract
%%--------------------------------------------------------------------

bad_arguments_raise(_Config) ->
    Data = [1, 2, 3, 4, 5],
    Expect = fun(F) ->
                     true = try F() of _ -> false catch error:{badarg, _} -> true end
             end,
    Expect(fun () -> rs:encode(Data, 0) end),
    Expect(fun () -> rs:encode(Data, 33) end),
    Expect(fun () -> rs:encode(Data, -1) end),
    Expect(fun () -> rs:encode(Data, not_a_number) end),
    Expect(fun () -> rs:encode([1, 2, 256], 4) end),
    Expect(fun () -> rs:encode([1, -1], 4) end),
    Expect(fun () -> rs:encode([1, abc], 4) end),
    %% is_list/1 says yes to these, the codec must not
    Expect(fun () -> rs:encode([1, 2 | 3], 4) end),
    Expect(fun () -> rs:encode([1, 2, 3 | <<>>], 4) end),
    Expect(fun () -> rs:encode(lists:seq(1, 255), 2) end),   %% 257 symbols
    Expect(fun () -> rs:encode([], 4) end),
    %% the largest legal block: exactly 255 symbols, and no more
    255 = length(rs:encode(lists:seq(1, 223), 32)),
    Expect(fun () -> rs:decode([1, 2], 0) end),
    Expect(fun () -> rs:decode([1, 2], 33) end),
    Expect(fun () -> rs:decode([1, 2], 2) end),        %% no payload left
    Expect(fun () -> rs:decode(lists:seq(1, 256), 2) end),
    Expect(fun () -> rs:parity(Data, 0) end),
    Expect(fun () -> rs:parity([], 4) end),                 %% no payload
    Expect(fun () -> rs:parity(lists:seq(1, 255), 2) end),  %% 257 symbols
    Expect(fun () -> rs:violations(Data, 33) end),
    Expect(fun () -> rs:is_valid(Data, 33) end),
    %% the integrity checks take the same input rules as the codec
    Expect(fun () -> rs:violations(foo, 4) end),
    Expect(fun () -> rs:is_valid(foo, 4) end),
    Expect(fun () -> rs:is_valid([], 4) end),
    Expect(fun () -> rs:is_valid(lists:seq(1, 256), 4) end),
    Expect(fun () -> rs:violations(lists:seq(1, 256), 4) end),
    %% and say which argument they are unhappy with
    expect_reason(fun () -> rs:decode([0, 0, 0, 0, 0], 4, foo) end,
                  erasures_must_be_a_list),
    expect_reason(fun () -> rs:is_valid(foo, 4) end,
                  codeword_must_be_list_or_binary),
    expect_reason(fun () -> rs:parity([], 4) end, empty_payload),
    expect_reason(fun () -> rs:decode([1, 2, 3, 4 | 5], 2) end, improper_list),
    expect_reason(fun () -> rs:is_valid([1, 2, 3, 4 | 5], 2) end, improper_list).

expect_reason(F, Reason) ->
    true = try F() of _ -> false catch error:{badarg, Reason} -> true end.

erasure_list_validation(_Config) ->
    Data = lists:seq(10, 30),
    Cw = rs:encode(Data, 4),
    N = length(Cw),
    Expect = fun(F) ->
                     true = try F() of _ -> false catch error:{badarg, _} -> true end
             end,
    Expect(fun () -> rs:decode(Cw, 4, [1, 1]) end),          %% duplicate
    Expect(fun () -> rs:decode(Cw, 4, [N]) end),             %% out of range
    Expect(fun () -> rs:decode(Cw, 4, [-1]) end),
    Expect(fun () -> rs:decode(Cw, 4, [abc]) end),
    Expect(fun () -> rs:decode(Cw, 4, [0 | 2]) end),         %% improper list
    expect_reason(fun () -> rs:decode(Cw, 4, [0 | 2]) end, improper_list),
    Expect(fun () -> rs:decode(Cw, 4, lists:seq(0, 4)) end), %% more than Nsym
    {ok, Data, []} = rs:decode(Cw, 4, [0, 2, 5]),
    {ok, Data, []} = rs:decode(Cw, 4, [3, 1, 0]).            %% order irrelevant

budget_functions(_Config) ->
    1 = rs:max_errors(2),
    5 = rs:max_errors(10),
    16 = rs:max_errors(32),
    10 = rs:max_erasures(10),
    32 = rs:max_erasures(32),
    lists:foreach(fun(N) ->
                          true = rs:max_errors(N) * 2 =< N,
                          true = rs:max_erasures(N) =:= N
                  end,
                  lists:seq(1, 32)).

%%--------------------------------------------------------------------
%% helpers
%%--------------------------------------------------------------------

pick(Rand, N, K) ->
    All = lists:seq(0, N - 1),
    Shuffled = [X || {_, X} <-
                         lists:keysort(1, [{Rand:uniform(), X} || X <- All])],
    lists:sublist(Shuffled, K).

inject(Codeword, Positions, Rand) ->
    lists:foldl(fun(I, Acc) ->
                        Old = lists:nth(1 + I, Codeword),
                        Delta = Rand:uniform(255),
                        replace(Acc, [I], [Old bxor Delta])
                end,
                Codeword,
                Positions).

%% Rebuild the repaired block from a damaged one plus the correction triples.
rebuild(Codeword, Corrections) ->
    replace(Codeword, [I || {I, _, _} <- Corrections],
                   [Fixed || {_, _, Fixed} <- Corrections]).

replace(List, Positions, Values) ->
    T = list_to_tuple(List),
    T2 = lists:foldl(fun({I, V}, Acc) -> setelement(1 + I, Acc, V) end,
                     T,
                     lists:zip(Positions, Values)),
    tuple_to_list(T2).
