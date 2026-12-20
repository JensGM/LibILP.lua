-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_post_tree.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- Post-ordering of a supernodal elimination tree.
--
--   k = H.amd.amd_post_tree(root, k, Child, Sibling, Order, Stack)
--
-- root: root of the tree; k: start numbering at k. Child [i] is the head of a link list of all
-- nodes that are children of node i in the tree (undefined on output); Sibling [f] is the next
-- child of the parent of f (not modified); Order [i] = k if node i is the kth node of the
-- reordered tree; Stack: workspace of size nn. Returns the next number.
local H = LibILP.highs
local amd = H.amd

local EMPTY = amd.EMPTY

function amd.amd_post_tree(root, k, Child, Sibling, Order, Stack)
    local f, head, h, i

    -- (HiGHS keeps a recursive version under #if 0: not ported)

    -- non-recursive version, using an explicit stack

    -- push root on the stack
    head = 0
    Stack[0] = root

    while head >= 0 do
        -- get head of stack
        i = Stack[head]

        if Child[i] ~= EMPTY then
            -- the children of i are not yet ordered
            -- push each child onto the stack in reverse order
            -- so that small ones at the head of the list get popped first
            -- and the biggest one at the end of the list gets popped last
            f = Child[i]
            while f ~= EMPTY do
                head = head + 1
                f = Sibling[f]
            end
            h = head

            f = Child[i]
            while f ~= EMPTY do
                Stack[h] = f
                h = h - 1
                f = Sibling[f]
            end

            -- delete child list so that i gets ordered next time we see it
            Child[i] = EMPTY
        else
            -- the children of i (if there were any) are already ordered
            -- remove i from the stack and order it. Front i is kth front
            head = head - 1

            Order[i] = k
            k = k + 1
        end
    end
    return k
end
