-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/CliqueStack.cpp and CliqueStack.h, HiGHS 1.16.0. MIT licence.
--
-- Class to manage the stack of cliques when processing the elimination tree in
-- serial (see CliqueStack.h for how it is used and an example).
--
-- The pointers it hands out are the stack vector and an offset:
--   local stack, offset, reallocation = cs:setup(clique_size)   (nil, nil when the clique is empty)
--   local child, offset, child_sn = cs:getChild()
local H = LibILP.highs
local Hipo = H.Hipo

local vec, vecResize = H.vec, H.vecResize

local CliqueStack = {}
CliqueStack.__index = CliqueStack
Hipo.CliqueStack = CliqueStack

function CliqueStack.new()
    return setmetatable({
        stack_ = vec(),
        workspace_ = nil, -- offset into stack_ (nil for nullptr)
        worksize_ = 0,
        empty_ = true,

        -- pairs (sn, size) of supernodes that got pushed: std::stack
        sn_pushed_ = { n = 0 },

        top_ = 0,
    }, CliqueStack)
end

function CliqueStack:init(stack_size)
    self.top_ = 0
    self.workspace_ = nil
    self.worksize_ = 0
    self.empty_ = false

    vecResize(self.stack_, stack_size, 0.0)
end

function CliqueStack:setup(clique_size)
    -- Clear workspace
    -- Returns the workspace (stack_ and an offset, or nil) and reallocation.

    local reallocation = false

    if clique_size > 0 then
        -- This should not trigger reallocation, because the resize in init is done
        -- with the maximum possible size of the stack.
        if self.top_ + clique_size > self.stack_.n then
            reallocation = true
            vecResize(self.stack_, self.top_ + clique_size, 0.0)
        end

        -- accessing stack[top] is valid only if the clique is not empty,
        -- otherwise it may be out of bounds.
        self.workspace_ = self.top_
        self.worksize_ = clique_size

        -- initialize workspace to zero
        local stack_ = self.stack_
        for i = self.workspace_, self.workspace_ + self.worksize_ - 1 do stack_[i] = 0.0 end
    end

    if self.workspace_ == nil then return nil, nil, reallocation end
    return self.stack_, self.workspace_, reallocation
end

function CliqueStack:empty() return self.empty_ end

function CliqueStack:getChild()
    -- Get the top of the stack, in terms of supernode ID of the child and pointer
    -- to its data.
    -- Returns the data (stack_ and an offset) and child_sn.

    local top = self.sn_pushed_[self.sn_pushed_.n - 1]
    local child_sn = top.first
    local child_size = top.second

    return self.stack_, self.top_ - child_size, child_sn
end

function CliqueStack:popChild()
    -- Remove top child from the stack

    local child_size = self.sn_pushed_[self.sn_pushed_.n - 1].second
    H.vecPop(self.sn_pushed_)

    self.top_ = self.top_ - child_size
end

function CliqueStack:pushWork(sn)
    -- Put the content of the workspace at the top of the stack

    if self.worksize_ > 0 then
        -- stack_[top_] has lower address than workspace, so no need to resize.
        -- std::memmove: the copy goes forward, and the target is not after the source
        local stack_, top_, workspace_ = self.stack_, self.top_, self.workspace_
        for i = 0, self.worksize_ - 1 do stack_[top_ + i] = stack_[workspace_ + i] end

        self.top_ = self.top_ + self.worksize_

        -- keep track of supernodes pushed
        H.vecPush(self.sn_pushed_, { first = sn, second = self.worksize_ })
    end

    self.worksize_ = 0
    self.workspace_ = nil
end
