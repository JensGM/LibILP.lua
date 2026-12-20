-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_list.h, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Implementation of doubly linked lists (see [1] section 5.5)
--
-- Maintain nelem elements in nlist doubly linked lists. Each element can belong
-- to zero or one list at a time.
--
-- The implementation uses arrays
--
--  flink[0..nelem+nlist-1],
--  blink[0..nelem+nlist-1].
--
-- In each array, the leading nelem entries store links, the trailing nlist
-- entries store heads. That is, for 0 <= i < nelem and 0 <= j < nlist:
--
--  flink[i]        next element in the list containing element i
--  blink[i]        previous element in the list containing element i
--  flink[nelem+j]  first element in list j
--  blink[nelem+j]  last element in list j
--
-- The forward link of the last element in a list points to its flink-head. The
-- backward link of the first element in a list points to its blink-head. For
-- empty lists the heads point to themselves. When an element is not in any list
-- its links point to itself.
--
-- Optionally the quantity min_list >= 1 can be updated such that lists
-- 1..min_list-1 are empty. Notice that list 0 is not covered by min_list.
--
-- [1] Istvan Maros, Computational Techniques of the Simplex Method
--
-- Methods:
--
--  lu_list_init
--  lu_list_add
--  lu_list_remove
--  lu_list_move
--  lu_list_swap
--
-- In the port flink and blink are each a table and an offset (they live in istore):
-- the C `flink[i]` is `F[f + i]`. `lu_int *min_list` is passed in (nil for NULL) and returned.
local H = LibILP.highs
local basiclu = H.basiclu

local MAX = basiclu.MAX

-- ==========================================================================
-- lu_list_init
--
-- Initialize all lists to empty.
-- ==========================================================================

-- min_list = lu_list_init(F, flink, Bl, blink, nelem, nlist, min_list)
function basiclu.lu_list_init(F, flink, Bl, blink, nelem, nlist, min_list)
    for i = 0, nelem + nlist - 1 do
        Bl[blink + i] = i
        F[flink + i] = i
    end
    if min_list then
        min_list = MAX(1, nlist)
    end
    return min_list
end

-- ==========================================================================
-- lu_list_add
--
-- Add element @elem to list @list. @elem must not be in any list already.
-- If list > 0 and min_list != NULL, update *min_list = min(*min_list, list).
-- ==========================================================================

-- min_list = lu_list_add(elem, list, F, flink, Bl, blink, nelem, min_list)
local function lu_list_add(elem, list, F, flink, Bl, blink, nelem, min_list)
    local temp
    -- append elem to the end of list
    temp = Bl[blink + nelem + list]
    Bl[blink + nelem + list] = elem
    Bl[blink + elem] = temp
    F[flink + temp] = elem
    F[flink + elem] = nelem + list
    if list > 0 and min_list and list < min_list then
        min_list = list
    end
    return min_list
end
basiclu.lu_list_add = lu_list_add

-- ==========================================================================
-- lu_list_remove
--
-- Remove element @elem from its list. If @elem was not in a list before,
-- then do nothing.
-- ==========================================================================

local function lu_list_remove(F, flink, Bl, blink, elem)
    F[flink + Bl[blink + elem]] = F[flink + elem]
    Bl[blink + F[flink + elem]] = Bl[blink + elem]
    F[flink + elem] = elem
    Bl[blink + elem] = elem
end
basiclu.lu_list_remove = lu_list_remove

-- ==========================================================================
-- lu_list_move
--
-- Remove element @elem from its list (if in a list) and add it to list @list.
-- ==========================================================================

-- min_list = lu_list_move(elem, list, F, flink, Bl, blink, nelem, min_list)
function basiclu.lu_list_move(elem, list, F, flink, Bl, blink, nelem, min_list)
    lu_list_remove(F, flink, Bl, blink, elem)
    return lu_list_add(elem, list, F, flink, Bl, blink, nelem, min_list)
end

-- ==========================================================================
-- lu_list_swap
--
-- Swap elements @e1 and @e2, which both must be in a list. If @e1 and @e2
-- are in the same list, then their positions are swapped. If they are in
-- different lists, then each is moved to the other's list.
-- ==========================================================================

function basiclu.lu_list_swap(F, flink, Bl, blink, e1, e2)
    local e1next = F[flink + e1]
    local e2next = F[flink + e2]
    local e1prev = Bl[blink + e1]
    local e2prev = Bl[blink + e2]

    if e1next == e2 then
        F[flink + e2] = e1
        Bl[blink + e1] = e2
        F[flink + e1prev] = e2
        Bl[blink + e2] = e1prev
        F[flink + e1] = e2next
        Bl[blink + e2next] = e1
    elseif e2next == e1 then
        F[flink + e1] = e2
        Bl[blink + e2] = e1
        F[flink + e2] = e1next
        Bl[blink + e1next] = e2
        F[flink + e2prev] = e1
        Bl[blink + e1] = e2prev
    else
        F[flink + e2] = e1next
        Bl[blink + e1next] = e2
        F[flink + e2prev] = e1
        Bl[blink + e1] = e2prev
        F[flink + e1prev] = e2
        Bl[blink + e2] = e1prev
        F[flink + e1] = e2next
        Bl[blink + e2next] = e1
    end
end
