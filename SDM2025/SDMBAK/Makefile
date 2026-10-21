FC = gfortran
FFLAGS = -O2 -std=legacy
BUILD = build
BUILD_ABS = $(abspath $(BUILD))
FIXED = $(filter-out sdmalloc.f,$(wildcard *.f))
FREE = sdmgrid0.f90 sdmgrid1.f90 sdmsmooth.f90
OBJECTS = $(BUILD)/sdmalloc.o $(patsubst %.f,$(BUILD)/%.o,$(FIXED)) $(patsubst %.f90,$(BUILD)/%.o,$(FREE))

.PHONY: all test unified-test synthetic-test
all: $(BUILD)/sdm2025

$(BUILD):
	mkdir -p $@

$(BUILD)/sdmalloc.o: sdmalloc.f | $(BUILD)
	cd $(BUILD) && $(FC) $(FFLAGS) -ffixed-line-length-none -c $(abspath $<) -o $(notdir $@)

# Original DC3D uses columns 73--80 for sequence numbers.
$(BUILD)/dc3d.o: dc3d.f | $(BUILD)
	cd $(BUILD) && $(FC) $(FFLAGS) -ffixed-line-length-72 -c $(abspath $<) -o $(notdir $@)

$(BUILD)/%.o: %.f $(BUILD)/sdmalloc.o
	cd $(BUILD) && $(FC) $(FFLAGS) -ffixed-line-length-none -c $(abspath $<) -o $(notdir $@)

$(BUILD)/%.o: %.f90 $(BUILD)/sdmalloc.o
	cd $(BUILD) && $(FC) $(FFLAGS) -c $(abspath $<) -o $(notdir $@)

$(BUILD)/sdm2025: $(OBJECTS)
	$(FC) $(FFLAGS) $^ -o $@

test: all
	SDM_TEST_BUILD=$(BUILD_ABS) python3 tests/test_variable_grid.py

unified-test: all
	python3 tests/test_unified.py --build $(BUILD_ABS) --output tests/results/$(notdir $(BUILD_ABS))

synthetic-test: all
	python3 tests/synthetic/run_comparison.py --build $(BUILD_ABS) --output tests/synthetic/results/$(notdir $(BUILD_ABS))/no_corrections
	python3 tests/synthetic/run_comparison.py --build $(BUILD_ABS) --corrections 3 --output tests/synthetic/results/$(notdir $(BUILD_ABS))/ramps
