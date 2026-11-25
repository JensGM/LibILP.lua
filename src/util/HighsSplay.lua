-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsSplay.h, HiGHS 1.16.0. MIT licence.
--
-- Top down splay trees stored in arrays, nodes named by integers, -1 for none.
--
-- The C++ functions take three lambdas: get_left(pos) and get_right(pos)
-- return references to the child links of a node, get_key(pos) its key. Every
-- caller in HiGHS (HighsGFkSolve, HPresolve) passes lambdas that index three
-- vectors, so here the vectors themselves are passed:
--
--   C++                                                   Lua
--   highs_splay(key, root, get_left, get_right, get_key)  H.highs_splay(key, root, left, right, keys)
--   highs_splay_link(node, root, ...)                     root = H.highs_splay_link(node, root, left, right, keys)
--   highs_splay_unlink(node, root, ...)                   root = H.highs_splay_unlink(node, root, left, right, keys)
--
-- `root` is a reference in the last two (HighsInt& root): it is passed in and
-- its new value returned. Keys are compared with < and >.
local H = LibILP.highs

-- top down splay operation to maintain a binary search tree. The search tree
-- is assumed to be stored in an array/vector and therefore uses integers
-- instead of pointers to link nodes. The splay operation on a given key will
-- return the new root node index. The new root node will be the node with the
-- given key, if it exists in the tree, and otherwise it is the node traversed
-- last in a binary tree search for the key.
local function highs_splay(key, root, left, right, keys)
    if root == -1 then return -1 end

    -- HighsInt Nleft = -1, Nright = -1; HighsInt* lright = &Nright; HighsInt* rleft = &Nleft;
    -- a pointer is the node whose link it points to: lright is &get_right(lrightNode),
    -- rleft is &get_left(rleftNode), and -1 stands for &Nright and &Nleft (no node is -1)
    local Nleft, Nright = -1, -1
    local lrightNode, rleftNode = -1, -1

    while true do
        if key < keys[root] then
            local l = left[root]
            if l == -1 then break end
            if key < keys[l] then
                local y = l
                left[root] = right[y]
                right[y] = root
                root = y
                if left[root] == -1 then break end
            end

            -- *rleft = root; rleft = &get_left(root);
            if rleftNode == -1 then Nleft = root else left[rleftNode] = root end
            rleftNode = root
            root = left[root]
        elseif key > keys[root] then
            local r = right[root]
            if r == -1 then break end
            if key > keys[r] then
                local y = r
                right[root] = left[y]
                left[y] = root
                root = y
                if right[root] == -1 then break end
            end

            -- *lright = root; lright = &get_right(root);
            if lrightNode == -1 then Nright = root else right[lrightNode] = root end
            lrightNode = root
            root = right[root]
        else
            break
        end
    end

    -- *lright = get_left(root); *rleft = get_right(root);
    if lrightNode == -1 then Nright = left[root] else right[lrightNode] = left[root] end
    if rleftNode == -1 then Nleft = right[root] else left[rleftNode] = right[root] end
    left[root] = Nright
    right[root] = Nleft

    return root
end
H.highs_splay = highs_splay

-- links a new node into the binary tree rooted at the given reference to the
-- root node. Equal keys are put to the right subtree. Returns the new root.
function H.highs_splay_link(linknode, root, left, right, keys)
    if root == -1 then
        left[linknode] = -1
        right[linknode] = -1
        root = linknode
        return root
    end

    root = highs_splay(keys[linknode], root, left, right, keys)

    if keys[linknode] < keys[root] then
        left[linknode] = left[root]
        right[linknode] = root
        left[root] = -1
    else
        right[linknode] = right[root]
        left[linknode] = root
        right[root] = -1
    end

    root = linknode
    return root
end

-- unlinks a node from the binary tree rooted at the given reference to the
-- root node. Returns the new root.
local function highs_splay_unlink(unlinknode, root, left, right, keys)
    root = highs_splay(keys[unlinknode], root, left, right, keys)

    -- in case keys can be equal it might happen that we did not splay the correct
    -- node to the top since equal keys are put to the right subtree, we recurse
    -- into that part of the tree
    if root ~= unlinknode then
        right[root] = highs_splay_unlink(unlinknode, right[root], left, right, keys)
        return root
    end

    if left[unlinknode] == -1 then
        root = right[unlinknode]
    else
        root = highs_splay(keys[unlinknode], left[unlinknode], left, right, keys)
        right[root] = right[unlinknode]
    end
    return root
end
H.highs_splay_unlink = highs_splay_unlink
