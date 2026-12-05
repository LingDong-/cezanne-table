# A table to arrange, after Cézanne - native macOS build.
#   make               build both apps
#   make table         the app (build/CezanneTable.app);  make run: build and open it
#   make vertical      the 9:16 version for videos, with the painting (build/CezanneVertical.app);  make run-vertical
#   make check         headless tools: physics checker / benchmark (build/physcheck, build/physcheck-exact)

APP      := build/CezanneTable.app
BIN      := $(APP)/Contents/MacOS/cezanne
VAPP     := build/CezanneVertical.app
VBIN     := $(VAPP)/Contents/MacOS/cezanne
PAINTING := ref/panier_de_pommes.jpg
ARCH     := -arch arm64 -mmacosx-version-min=13.0
OPT      := -O3 -mcpu=apple-m1
CXXFLAGS := $(ARCH) $(OPT) -std=c++17 -Wall -Wno-unused-variable -Wno-unused-function -Isrc
OBJCFLAGS:= $(CXXFLAGS) -fobjc-arc
LIBS     := -framework Cocoa -framework Metal -framework MetalKit -framework QuartzCore \
            -framework AudioToolbox -framework CoreAudio -framework UniformTypeIdentifiers

CORE     := sim props sound
OBJS     := $(addprefix build/obj/,$(addsuffix .o,$(CORE) render app))
VOBJS    := $(addprefix build/obj/,$(addsuffix .o,$(CORE) render app_vertical))
HDRS     := $(wildcard src/*.h)

all: table vertical
table: $(BIN) $(APP)/Contents/Resources/default.metallib $(APP)/Contents/Info.plist
vertical: $(VBIN) $(VAPP)/Contents/Resources/default.metallib $(VAPP)/Contents/Resources/panier_de_pommes.jpg $(VAPP)/Contents/Info.plist

$(PAINTING):
	mkdir -p ref
	curl -L -o $(PAINTING) https://thumb.wikimedia.org/wikipedia/commons/thumb/3/38/Paul_C%C3%A9zanne_-_The_Basket_of_Apples_-_1926.252_-_Art_Institute_of_Chicago.jpg/1920px-Paul_C%C3%A9zanne_-_The_Basket_of_Apples_-_1926.252_-_Art_Institute_of_Chicago.jpg?utm_source=en.wikipedia.org&utm_campaign=imageinfo&utm_content=thumbnail

build/obj/%.o: src/%.cpp $(HDRS) | build/obj
	clang++ $(CXXFLAGS) -c $< -o $@
build/obj/%.o: src/%.mm $(HDRS) | build/obj
	clang++ $(OBJCFLAGS) -c $< -o $@

build/obj/app_vertical.o: src/app.mm $(HDRS) | build/obj
	clang++ $(OBJCFLAGS) -DPORTRAIT=1 -c $< -o $@

$(BIN): $(OBJS)
	@mkdir -p $(APP)/Contents/MacOS
	clang++ $(ARCH) $(OBJS) $(LIBS) -o $@
$(VBIN): $(VOBJS)
	@mkdir -p $(VAPP)/Contents/MacOS
	clang++ $(ARCH) $(VOBJS) $(LIBS) -o $@

build/obj/default.metallib: src/shaders.metal | build/obj
	xcrun -sdk macosx metal -O3 -ffast-math -c $< -o build/obj/shaders.air
	xcrun -sdk macosx metallib build/obj/shaders.air -o $@
%/Contents/Resources/default.metallib: build/obj/default.metallib
	@mkdir -p $(dir $@)
	cp $< $@
$(VAPP)/Contents/Resources/panier_de_pommes.jpg: $(PAINTING)
	@mkdir -p $(dir $@)
	cp $< $@

$(APP)/Contents/Info.plist: src/Info.plist
	@mkdir -p $(APP)/Contents
	cp $< $@
$(VAPP)/Contents/Info.plist: src/Info.plist
	@mkdir -p $(VAPP)/Contents
	sed -e 's/Cezanne Table/Cezanne Vertical/; s/local.cezanne-table/local.cezanne-vertical/; s/A table to arrange, after Cézanne/The basket of apples, after Cézanne/' $< > $@

build/obj:
	@mkdir -p build/obj

run: table
	open $(APP)
run-vertical: vertical
	open $(VAPP)

# ── headless tools ──
check: build/physcheck build/physcheck-exact

build/physcheck: tool/physcheck.cpp $(addprefix src/,$(addsuffix .cpp,$(CORE))) $(HDRS)
	clang++ $(CXXFLAGS) tool/physcheck.cpp $(addprefix src/,$(addsuffix .cpp,$(CORE))) -framework AudioToolbox -framework CoreAudio -o $@

# bit-for-bit with the browser: V8's Math.hypot, no fused multiply-add
build/physcheck-exact: tool/physcheck.cpp $(addprefix src/,$(addsuffix .cpp,$(CORE))) $(HDRS)
	clang++ $(CXXFLAGS) -DJS_EXACT -ffp-contract=off tool/physcheck.cpp $(addprefix src/,$(addsuffix .cpp,$(CORE))) -framework AudioToolbox -framework CoreAudio -o $@

clean:
	rm -rf build/obj $(APP) $(VAPP) build/physcheck build/physcheck-exact

.PHONY: all table vertical run run-vertical check clean
