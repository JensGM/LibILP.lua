-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_postorder.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- Perform a postordering (via depth-first search) of an assembly tree.
--
--   H.amd.amd_postorder(nn, Parent, Nv, Fsize, Order, Child, Sibling, Stack)
--
-- Inputs, not modified: nodes are in the range 0..nn-1; Parent [j] is the parent of j, or
-- EMPTY if root; Nv [j] > 0 number of pivots represented by node j, or zero if j is not a
-- node; Fsize [j]: size of node j. Output: Order, the post-order. Child, Sibling, Stack:
-- workspaces of size nn.
local H = LibILP.highs
local amd = H.amd

local EMPTY = amd.EMPTY
local amd_post_tree = amd.amd_post_tree

function amd.amd_postorder(nn, Parent, Nv, Fsize, Order, Child, Sibling, Stack)
    local parent, frsize, f, fprev, maxfrsize, bigfprev, bigf, fnext, k

    for j = 0, nn - 1 do
        Child[j] = EMPTY
        Sibling[j] = EMPTY
    end

    -- place the children in link lists - bigger elements tend to be last

    for j = nn - 1, 0, -1 do
        if Nv[j] > 0 then
            -- this is an element
            parent = Parent[j]
            if parent ~= EMPTY then
                -- place the element in link list of the children its parent
                -- bigger elements will tend to be at the end of the list
                Sibling[j] = Child[parent]
                Child[parent] = j
            end
        end
    end

    -- place the largest child last in the list of children for each node

    for i = 0, nn - 1 do
        if Nv[i] > 0 and Child[i] ~= EMPTY then
            -- find the biggest element in the child list
            fprev = EMPTY
            maxfrsize = EMPTY
            bigfprev = EMPTY
            bigf = EMPTY
            f = Child[i]
            while f ~= EMPTY do
                frsize = Fsize[f]
                if frsize >= maxfrsize then
                    -- this is the biggest seen so far
                    maxfrsize = frsize
                    bigfprev = fprev
                    bigf = f
                end
                fprev = f
                f = Sibling[f]
            end

            fnext = Sibling[bigf]

            if fnext ~= EMPTY then
                -- if fnext is EMPTY then bigf is already at the end of list

                if bigfprev == EMPTY then
                    -- delete bigf from the element of the list
                    Child[i] = fnext
                else
                    -- delete bigf from the middle of the list
                    Sibling[bigfprev] = fnext
                end

                -- put bigf at the end of the list
                Sibling[bigf] = EMPTY

                Sibling[fprev] = bigf
            end
        end
    end

    -- postorder the assembly tree

    for i = 0, nn - 1 do
        Order[i] = EMPTY
    end

    k = 0

    for i = 0, nn - 1 do
        if Parent[i] == EMPTY and Nv[i] > 0 then
            k = amd_post_tree(i, k, Child, Sibling, Order, Stack)
        end
    end
end
