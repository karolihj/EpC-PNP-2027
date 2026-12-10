# Builds resting_state_2d and two_cells_3d against a serial MFEM build with
# SuiteSparse (UMFPACK). MFEM_DIR is the folder where MFEM was built:
#   make MFEM_DIR=/path/to/mfem
MFEM_DIR ?= $(HOME)/mfem-4.8
include $(MFEM_DIR)/config/config.mk

MODEL = pnp_model.cpp pnp_model.hpp

all: resting_state_2d two_cells_3d

resting_state_2d: resting_state_2d.cpp $(MODEL)
	$(MFEM_CXX) $(MFEM_FLAGS) resting_state_2d.cpp pnp_model.cpp -o $@ $(MFEM_LIBS)

two_cells_3d: two_cells_3d.cpp $(MODEL)
	$(MFEM_CXX) $(MFEM_FLAGS) two_cells_3d.cpp pnp_model.cpp -o $@ $(MFEM_LIBS)

clean:
	rm -f resting_state_2d two_cells_3d

.PHONY: all clean
