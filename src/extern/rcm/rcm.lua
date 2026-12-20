-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/rcm/rcm.cpp and rcm.h, HiGHS 1.16.0. MIT licence.
-- Taken by HiGHS from sparsepak (https://people.sc.fsu.edu/~jburkardt/f77_src/sparsepak/
-- sparsepak.html), available under MIT license; Copyright (c) 2005 Alan George, Joseph Liu,
-- John Burkardt.
--
-- Function to compute Reverse Cuthill-McKee ordering. HiGHS's changes to sparsepak:
-- - Type int substituted with HighsInt
-- - Added return codes for errors.
-- - Input matrix made const.
-- - Permutation returned with zero-based numbering.
-- - Input matrix provided with zero-base numbering.
--
-- Reference: Alan George, Joseph Liu, Computer Solution of Large Sparse Positive Definite
-- Systems, Prentice Hall, 1981.
--
--   status = H.rcm.genrcm(node_num, adj_num, adj_row, adj, perm)
--
-- node_num: the number of nodes; adj_num: the number of adjacency entries; adj_row: H.vec of
-- size node_num+1, zero-based pointers (the adjacency of node i is adj [adj_row [i]] ...
-- adj [adj_row [i+1]-1]); adj: H.vec of the zero-based adjacent nodes; perm: H.vec of size
-- node_num, filled in place with the RCM ordering (zero-based). Returns 0, or 1 on an error.
--
-- Inside, the code works with sparsepak's one-based node numbers, as in HiGHS (offset). The
-- static helpers are local functions here; where C passes a pointer into the middle of an
-- array (perm + num - 1), the Lua function takes the array and the offset of its first entry.
local H = LibILP.highs

H.rcm = H.rcm or {}
local rcm = H.rcm

local floor = math.floor
local vecNew = H.vecNew

-- offset from C to Fortran numbering
local offset = 1

--****************************************************************************80
--
--  Purpose:
--
--    degree() computes the degrees of the nodes in the connected component.
--
--  Discussion:
--
--    The connected component is specified by MASK and ROOT.
--    Nodes for which MASK is zero are ignored.
--
--  Input:
--
--    int ROOT, the node that defines the connected component.
--    int ADJ_NUM, the number of adjacency entries.
--    int ADJ_ROW[NODE_NUM+1]. Information about row I is stored in entries ADJ_ROW(I) through
--    ADJ_ROW(I+1)-1 of ADJ.
--    int ADJ[ADJ_NUM], the adjacency structure. For each row, it contains the column indices
--    of the nonzero entries.
--    int MASK[NODE_NUM], is nonzero for those nodes which are to be considered.
--    int NODE_NUM, the number of nodes.
--
--  Output:
--
--    int DEG[NODE_NUM], contains, for each  node in the connected component, its degree.
--    int *ICCSIZE, the number of nodes in the connected component.
--    int LS[NODE_NUM], stores in entries 1 through ICCSIZE the nodes in the connected
--    component, starting with ROOT, and proceeding by levels.
--
--   iccsze = rcm_degree(root, adj_num, adj_row, adj, mask, deg, ls, ls_off, node_num)
local function rcm_degree(root, adj_num, adj_row, adj, mask, deg, ls, ls_off, node_num)
    local ideg, jstop, jstrt, lbegin, lvlend, lvsize, nbr, node
    local iccsze
    --
    --  The sign of ADJ_ROW(I) is used to indicate if node I has been considered.
    --  Use a separate array instead, to keep adj_row const.
    local mark = vecNew(node_num, 1)

    ls[ls_off + 0] = root
    mark[root - 1] = -1
    lvlend = 0
    iccsze = 1
    --
    --  LBEGIN is the pointer to the beginning of the current level, and
    --  LVLEND points to the end of this level.
    --
    while true do
        lbegin = lvlend + 1
        lvlend = iccsze
        --
        --  Find the degrees of nodes in the current level,
        --  and at the same time, generate the next level.
        --
        for i = lbegin, lvlend do
            node = ls[ls_off + i - 1]
            jstrt = adj_row[node - 1] + offset
            jstop = adj_row[node] - 1 + offset
            ideg = 0

            for j = jstrt, jstop do
                nbr = adj[j - 1] + offset

                if mask[nbr - 1] ~= 0 then
                    ideg = ideg + 1

                    if 0 <= mark[nbr - 1] then
                        mark[nbr - 1] = -1
                        iccsze = iccsze + 1
                        ls[ls_off + iccsze - 1] = nbr
                    end
                end
            end
            deg[node - 1] = ideg
        end
        --
        --  Compute the current level width.
        --
        lvsize = iccsze - lvlend
        --
        --  If the current level width is nonzero, generate another level.
        --
        if lvsize == 0 then
            break
        end
    end
    --
    --  Reset ADJ_ROW to its correct sign and return. (A loop that does nothing in HiGHS:
    --  node = ls[i] - 1 for each i.)
    --
    return iccsze
end

--****************************************************************************80
--
--  Purpose:
--
--    i4vec_reverse() reverses the elements of an I4VEC.
--
--   rcm_i4vec_reverse(n, a, a_off)
local function rcm_i4vec_reverse(n, a, a_off)
    local j
    for i = 0, floor(n / 2) - 1 do
        j = a[a_off + i]
        a[a_off + i] = a[a_off + n - 1 - i]
        a[a_off + n - 1 - i] = j
    end
end

--****************************************************************************80
--
--  Purpose:
--
--    level_set() generates the connected level structure rooted at a given node.
--
--  Discussion:
--
--    Only nodes for which MASK is nonzero will be considered.
--
--    The root node chosen by the user is assigned level 1, and masked.
--    All (unmasked) nodes reachable from a masked node in level 1 are
--    assigned level 2 and masked.  The process continues until there
--    are no unmasked nodes adjacent to any node in the current level.
--    The number of levels may vary between 2 and NODE_NUM.
--
--  Input:
--
--    int ROOT, the node at which the level structure is to be rooted.
--    int ADJ_NUM, ADJ_ROW[NODE_NUM+1], ADJ[ADJ_NUM]: the adjacency structure.
--    int MASK[NODE_NUM]. On input, only nodes with nonzero MASK are to be processed. On
--    output, those nodes which were included in the level set have MASK set to 1.
--    int NODE_NUM, the number of nodes.
--
--  Output:
--
--    int *LEVEL_NUM, the number of levels in the level structure. ROOT is in level 1. The
--    neighbors of ROOT are in level 2, and so on.
--    int LEVEL_ROW[NODE_NUM+1], LEVEL[NODE_NUM], the rooted level structure.
--
--   level_num = rcm_level_set(root, adj_num, adj_row, adj, mask, level_row, level, level_off, node_num)
local function rcm_level_set(root, adj_num, adj_row, adj, mask, level_row, level, level_off, node_num)
    local iccsze, jstop, jstrt, lbegin, lvlend, lvsize, nbr, node
    local level_num

    mask[root - 1] = 0
    level[level_off + 0] = root
    level_num = 0
    lvlend = 0
    iccsze = 1
    --
    --  LBEGIN is the pointer to the beginning of the current level, and
    --  LVLEND points to the end of this level.
    --
    while true do
        lbegin = lvlend + 1
        lvlend = iccsze
        level_num = level_num + 1
        level_row[level_num - 1] = lbegin
        --
        --  Generate the next level by finding all the masked neighbors of nodes
        --  in the current level.
        --
        for i = lbegin, lvlend do
            node = level[level_off + i - 1]
            jstrt = adj_row[node - 1] + offset
            jstop = adj_row[node] - 1 + offset

            for j = jstrt, jstop do
                nbr = adj[j - 1] + offset

                if mask[nbr - 1] ~= 0 then
                    iccsze = iccsze + 1
                    level[level_off + iccsze - 1] = nbr
                    mask[nbr - 1] = 0
                end
            end
        end
        --
        --  Compute the current level width (the number of nodes in the new level).
        --
        lvsize = iccsze - lvlend
        --
        --  If no nodes were added to the current level, we are done.
        --
        if lvsize <= 0 then
            break
        end
    end

    level_row[level_num] = lvlend + 1
    --
    --  Reset MASK to 1 for the nodes in the level structure.
    --
    for i = 0, iccsze - 1 do
        mask[level[level_off + i] - 1] = 1
    end

    return level_num
end

--****************************************************************************80
--
--  Purpose:
--
--    rcm() renumbers a connected component by the reverse Cuthill McKee algorithm.
--
--  Discussion:
--
--    The connected component is specified by a node ROOT and a mask.
--    The numbering starts at the root node.
--
--    An outline of the algorithm is as follows:
--
--    X(1) = ROOT.
--
--    for ( I = 1 to N-1)
--      Find all unlabeled neighbors of X(I),
--      assign them the next available labels, in order of increasing degree.
--
--    When done, reverse the ordering.
--
--  Input:
--
--    int ROOT, the node that defines the connected component. It is used as the starting
--    point for the RCM ordering.
--    int ADJ_NUM, ADJ_ROW[NODE_NUM+1], ADJ[ADJ_NUM]: the adjacency structure.
--    int MASK[NODE_NUM], a mask for the nodes. Only those nodes with nonzero input mask
--    values are considered by the routine. The nodes numbered by RCM will have their mask
--    values set to zero.
--    int NODE_NUM, the number of nodes.
--
--  Output:
--
--    int PERM[NODE_NUM], the RCM ordering.
--    int *ICCSZE, the size of the connected component that has been numbered.
--
--  Local:
--
--    int DEG[NODE_NUM], a temporary vector used to hold the degree of the nodes in the
--    section graph specified by mask and root.
--
--   status, iccsze = rcm_rcm(root, adj_num, adj_row, adj, mask, perm, perm_off, node_num)
--   (Highs_rcm in HiGHS)
local function rcm_rcm(root, adj_num, adj_row, adj, mask, perm, perm_off, node_num)
    local deg, fnbr, jstop, jstrt, k, l, lbegin, lnbr, lperm, lvlend, nbr, node
    local iccsze
    --
    --  If node_num out of bounds, something is wrong.
    --
    if node_num < 1 then
        -- HIGHS_ORDERING_PRINT("RCM(): Fatal error!\n  Unacceptable input value of NODE_NUM\n"):
        -- dropped
        return 1, iccsze
    end
    --
    --  If the root is out of bounds, something is wrong.
    --
    if root < 1 or node_num < root then
        -- HIGHS_ORDERING_PRINT("RCM(): Fatal error!\n  Unacceptable input value of ROOT\n"):
        -- dropped
        return 1, iccsze
    end
    --
    --  Allocate memory for the degree array.
    --
    deg = vecNew(node_num, 0)
    --
    --  Find the degrees of the nodes in the component specified by MASK and ROOT.
    --
    iccsze = rcm_degree(root, adj_num, adj_row, adj, mask, deg, perm, perm_off, node_num)
    --
    --  If the connected component size is less than 1, something is wrong.
    --
    if iccsze < 1 then
        -- HIGHS_ORDERING_PRINT("RCM(): Fatal error!\n  Unacceptable connected component size
        -- returned from DEGREE\n"): dropped
        return 1, iccsze
    end
    --
    --  Set the mask value for the root.
    --
    mask[root - 1] = 0
    --
    --  If the connected component is a singleton, there is no ordering necessary.
    --
    if iccsze == 1 then
        return 0, iccsze
    end
    --
    --  Carry out the reordering.
    --
    --  LBEGIN and LVLEND point to the beginning and
    --  the end of the current level respectively.
    --
    lvlend = 0
    lnbr = 1

    while lvlend < lnbr do
        lbegin = lvlend + 1
        lvlend = lnbr

        for i = lbegin, lvlend do
            --
            --  For each node in the current level...
            --
            node = perm[perm_off + i - 1]
            jstrt = adj_row[node - 1] + offset
            jstop = adj_row[node] - 1 + offset
            --
            --  Find the unnumbered neighbors of NODE.
            --
            --  FNBR and LNBR point to the first and last neighbors
            --  of the current node in PERM.
            --
            fnbr = lnbr + 1

            for j = jstrt, jstop do
                nbr = adj[j - 1] + offset

                if mask[nbr - 1] ~= 0 then
                    lnbr = lnbr + 1
                    mask[nbr - 1] = 0
                    perm[perm_off + lnbr - 1] = nbr
                end
            end
            --
            --  If no neighbors, skip to next node in this level. (continue in C)
            --
            if lnbr > fnbr then
                --
                --  Sort the neighbors of NODE in increasing order by degree.
                --  Linear insertion is used.
                --
                k = fnbr

                while k < lnbr do
                    l = k
                    k = k + 1
                    nbr = perm[perm_off + k - 1]

                    while fnbr < l do
                        lperm = perm[perm_off + l - 1]

                        if deg[lperm - 1] <= deg[nbr - 1] then
                            break
                        end

                        perm[perm_off + l] = lperm
                        l = l - 1
                    end
                    perm[perm_off + l] = nbr
                end
            end
        end
    end
    --
    --  We now have the Cuthill-McKee ordering.
    --  Reverse it to get the Reverse Cuthill-McKee ordering.
    --
    rcm_i4vec_reverse(iccsze, perm, perm_off)

    return 0, iccsze
end

--****************************************************************************80
--
--  Purpose:
--
--    root_find() finds a pseudo-peripheral node.
--
--  Discussion:
--
--    The diameter of a graph is the maximum distance (number of edges)
--    between any two nodes of the graph.
--
--    The eccentricity of a node is the maximum distance between that
--    node and any other node of the graph.
--
--    A peripheral node is a node whose eccentricity equals the
--    diameter of the graph.
--
--    A pseudo-peripheral node is an approximation to a peripheral node;
--    it may be a peripheral node, but all we know is that we tried our
--    best.
--
--    The routine is given a graph, and seeks pseudo-peripheral nodes,
--    using a modified version of the scheme of Gibbs, Poole and
--    Stockmeyer.  It determines such a node for the section subgraph
--    specified by MASK and ROOT.
--
--    The routine also determines the level structure associated with
--    the given pseudo-peripheral node; that is, how far each node
--    is from the pseudo-peripheral node.  The level structure is
--    returned as a list of nodes LS, and pointers to the beginning
--    of the list of nodes that are at a distance of 0, 1, 2, ...,
--    NODE_NUM-1 from the pseudo-peripheral node.
--
--  Reference:
--
--    Norman Gibbs, William Poole, Paul Stockmeyer,
--    An Algorithm for Reducing the Bandwidth and Profile of a Sparse Matrix,
--    SIAM Journal on Numerical Analysis,
--    Volume 13, pages 236-250, 1976.
--
--    Norman Gibbs,
--    Algorithm 509: A Hybrid Profile Reduction Algorithm,
--    ACM Transactions on Mathematical Software,
--    Volume 2, pages 378-387, 1976.
--
--  Input:
--
--    int *ROOT. On input, ROOT is a node in the the component of the graph for which a
--    pseudo-peripheral node is sought.
--    int ADJ_NUM, ADJ_ROW[NODE_NUM+1], ADJ[ADJ_NUM]: the adjacency structure.
--    int MASK[NODE_NUM], specifies a section subgraph. Nodes for which MASK is zero are
--    ignored by FNROOT.
--    int NODE_NUM, the number of nodes.
--
--  Output:
--
--    int *ROOT, the pseudo-peripheral node obtained.
--    int *LEVEL_NUM, is the number of levels in the level structure rooted at the node ROOT.
--    int LEVEL_ROW(NODE_NUM+1), LEVEL(NODE_NUM), the level structure array pair containing the
--    level structure found.
--
--   root, level_num = rcm_root_find(root, adj_num, adj_row, adj, mask, level_row, level, level_off, node_num)
local function rcm_root_find(root, adj_num, adj_row, adj, mask, level_row, level, level_off, node_num)
    local iccsze, jstrt, kstop, kstrt, level_num2, mindeg, nabor, ndeg, node
    local level_num
    --
    --  Determine the level structure rooted at ROOT.
    --
    level_num = rcm_level_set(root, adj_num, adj_row, adj, mask, level_row, level, level_off, node_num)
    --
    --  Count the number of nodes in this level structure.
    --
    iccsze = level_row[level_num] - 1
    --
    --  Extreme case:
    --    A complete graph has a level set of only a single level.
    --    Every node is equally good (or bad).
    --
    if level_num == 1 then
        return root, level_num
    end
    --
    --  Extreme case:
    --    A "line graph" 0--0--0--0--0 has every node in its only level.
    --    By chance, we've stumbled on the ideal root.
    --
    if level_num == iccsze then
        return root, level_num
    end
    --
    --  Pick any node from the last level that has minimum degree
    --  as the starting point to generate a new level set.
    --
    while true do
        mindeg = iccsze

        jstrt = level_row[level_num - 1]
        root = level[level_off + jstrt - 1]

        if jstrt < iccsze then
            for j = jstrt, iccsze do
                node = level[level_off + j - 1]
                ndeg = 0
                kstrt = adj_row[node - 1] + offset
                kstop = adj_row[node] - 1 + offset

                for k = kstrt, kstop do
                    nabor = adj[k - 1] + offset
                    if 0 < mask[nabor - 1] then
                        ndeg = ndeg + 1
                    end
                end

                if ndeg < mindeg then
                    root = node
                    mindeg = ndeg
                end
            end
        end
        --
        --  Generate the rooted level structure associated with this node.
        --
        level_num2 = rcm_level_set(root, adj_num, adj_row, adj, mask, level_row, level, level_off, node_num)
        --
        --  If the number of levels did not increase, accept the new ROOT.
        --
        if level_num2 <= level_num then
            break
        end

        level_num = level_num2
        --
        --  In the unlikely case that ROOT is one endpoint of a line graph,
        --  we can exit now.
        --
        if iccsze <= level_num then
            break
        end
    end

    return root, level_num
end

--****************************************************************************80
--
--  Purpose:
--
--    genrcm() finds the reverse Cuthill-Mckee ordering for a general graph.
--
--  Discussion:
--
--    For each connected component in the graph, the routine obtains
--    an ordering by calling RCM.
--
--  Input:
--
--    int NODE_NUM, the number of nodes.
--    int ADJ_NUM, the number of adjacency entries.
--    int ADJ_ROW[NODE_NUM+1]. Information about row I is stored in entries ADJ_ROW(I) through
--    ADJ_ROW(I+1)-1 of ADJ.
--    int ADJ[ADJ_NUM], the adjacency structure. For each row, it contains the column indices
--    of the nonzero entries.
--
--  Output:
--
--    int PERM[NODE_NUM], the RCM ordering.
--
--  Local:
--
--    int LEVEL_ROW[NODE_NUM+1], the index vector for a level structure. The level structure
--    is stored in the currently unused spaces in the permutation vector PERM.
--    int MASK[NODE_NUM], marks variables that have been numbered.
--
--   status = H.rcm.genrcm(node_num, adj_num, adj_row, adj, perm)   (Highs_genrcm in HiGHS)
function rcm.genrcm(node_num, adj_num, adj_row, adj, perm)
    local iccsze, level_num, level_row, mask, num, root, failed

    level_row = vecNew(node_num + 1, 0)
    mask = vecNew(node_num, 0)

    for i = 0, node_num - 1 do
        mask[i] = 1
    end

    num = 1

    for i = 0, node_num - 1 do
        --
        --  For each masked connected component...
        --
        if mask[i] ~= 0 then
            root = i + 1
            --
            --  Find a pseudo-peripheral node ROOT.  The level structure found by
            --  ROOT_FIND is stored starting at PERM(NUM).
            --
            root, level_num = rcm_root_find(root, adj_num, adj_row, adj, mask, level_row, perm, num - 1, node_num)
            --
            --  RCM orders the component using ROOT as the starting node.
            --
            failed, iccsze = rcm_rcm(root, adj_num, adj_row, adj, mask, perm, num - 1, node_num)
            if failed ~= 0 then
                return 1
            end

            num = num + iccsze
            --
            --  We can stop once every node is in one of the connected components.
            --
            if node_num < num then
                break
            end
        end
    end

    -- HiGHS: the permutation is returned with zero-based numbering
    for i = 0, node_num - 1 do
        perm[i] = perm[i] - offset
    end

    return 0
end
