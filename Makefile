# Compiler and flags
CXX       = g++
CXXFLAGS  = -O3 -march=native -std=c++17 -I include
LIBS      = -larmadillo

# Directories
SRC_DIR   = src
BUILD_DIR = build
EXE_DIR   = $(BUILD_DIR)/exe
OUT_DIR   = output

# Common source files (without mains)
COMMON_SRC = $(SRC_DIR)/Particle.cpp \
              $(SRC_DIR)/PenningTrap.cpp \
              $(SRC_DIR)/utils.cpp

COMMON_OBJ = $(COMMON_SRC:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)

# Executables
EXE_SINGLE = $(EXE_DIR)/single_particle
EXE_TWO    = $(EXE_DIR)/two_particle
EXE_MULTI  = $(EXE_DIR)/multiple_particle
EXE_MULTI_ZOOM  = $(EXE_DIR)/resonance_zoom

# Default rule: build all
all: $(EXE_SINGLE) $(EXE_TWO) $(EXE_MULTI) $(EXE_MULTI_ZOOM)
	@echo "\nAll executables built successfully in $(EXE_DIR)/\n"

# --- Build individual executables ---

$(EXE_SINGLE): $(COMMON_OBJ) $(BUILD_DIR)/main_single_particle.o
	mkdir -p $(EXE_DIR)
	$(CXX) $(COMMON_OBJ) $(BUILD_DIR)/main_single_particle.o -o $@ $(LIBS)
	@echo "🔹 Built: $@"

$(EXE_TWO): $(COMMON_OBJ) $(BUILD_DIR)/main_two_particle.o
	mkdir -p $(EXE_DIR)
	$(CXX) $(COMMON_OBJ) $(BUILD_DIR)/main_two_particle.o -o $@ $(LIBS)
	@echo "🔹 Built: $@"

$(EXE_MULTI): $(COMMON_OBJ) $(BUILD_DIR)/main_multiple_particle.o
	mkdir -p $(EXE_DIR)
	$(CXX) $(COMMON_OBJ) $(BUILD_DIR)/main_multiple_particle.o -o $@ $(LIBS)
	@echo "🔹 Built: $@"
	
$(EXE_MULTI_ZOOM): $(COMMON_OBJ) $(BUILD_DIR)/main_resonance_zoom.o
	mkdir -p $(EXE_DIR)
	$(CXX) $(COMMON_OBJ) $(BUILD_DIR)/main_resonance_zoom.o -o $@ $(LIBS)
	@echo "🔹 Built: $@"

# --- Generic compilation rule for .o files ---
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp
	mkdir -p $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# --- Run targets ---
run-single:
	mkdir -p $(OUT_DIR)
	@echo "\nRunning single-particle simulation...\n"
	./$(EXE_SINGLE)
	@echo "\nOutput files saved in $(OUT_DIR)/\n"

run-two:
	mkdir -p $(OUT_DIR)
	@echo "\nRunning two-particle simulation...\n"
	./$(EXE_TWO)
	@echo "\n Output files saved in $(OUT_DIR)/\n"

run-multi:
	mkdir -p $(OUT_DIR)
	@echo "\nRunning multi-particle simulation...\n"
	./$(EXE_MULTI)
	@echo "\nOutput files saved in $(OUT_DIR)/\n"

run-multi-zoom:
	mkdir -p $(OUT_DIR)
	@echo "\nRunning zoomed multi-particle simulation...\n"
	./$(EXE_MULTI_ZOOM)
	@echo "\n Output files saved in $(OUT_DIR)/\n"

# --- Cleanup ---
clean:
	rm -rf $(BUILD_DIR) $(OUT_DIR)
	@echo "🧹 Cleaned build and output directories.\n"
