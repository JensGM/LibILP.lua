# Builds the form of LibILP that the game loads.
#
#   make                       write target/ from the source (tools/build.lua)
#   make link ADDONS="DIR"     and point DIR/LibILP at target/ (DIR: the game's
#                              Interface/AddOns folder)
#   make clean                 remove target/
#
# With the link in place, a change under src/ reaches the game only after
# another `make` and a /reload. target/ is replaced as a whole, so it never
# holds a half-written build.
#
# tools/xprofile.txt names the hot calls by the line they are defined on. It
# goes stale as the source changes: the build stays correct (every inlining is
# guarded), it only inlines fewer calls until the profile is remade.

LUA ?= luajit
OUT ?= target
PASSES2 ?= xinline,cmath,cse,fwd,xprofile=tools/xprofile.txt

SOURCES := LibILP.toc LibILP.lua Bench.lua LICENSE tools/xprofile.txt \
	$(shell find src tools -name '*.lua')

.PHONY: all link clean

all: $(OUT)/.built

$(OUT)/.built: $(SOURCES)
	rm -rf $(OUT).tmp
	$(LUA) tools/build.lua --out $(OUT).tmp --passes2=$(PASSES2)
	cp LICENSE $(OUT).tmp/
	rm -rf $(OUT)
	mv $(OUT).tmp $(OUT)
	touch $@

link: all
	@test -n "$(ADDONS)" || { echo 'usage: make link ADDONS="/path/to/Interface/AddOns"'; exit 1; }
	ln -sfn "$(abspath $(OUT))" "$(ADDONS)/LibILP"

clean:
	rm -rf $(OUT) $(OUT).tmp
