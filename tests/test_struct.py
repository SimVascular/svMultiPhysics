from .conftest import run_with_reference, skip_if_no_trilinos
import os
import subprocess

# Common folder for all tests in this file
base_folder = "struct"

# Fields to test
fields = [
    "Cauchy_stress",
    "Def_grad",
    "Displacement",
    "Jacobian",
    "Jacobian",
    "Stress",
    "Strain",
    "Velocity",
    "VonMises_stress",
]


def test_LV_Guccione_passive(n_proc):
    test_folder = "LV_Guccione_passive"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_LV_HolzapfelOgden_active(n_proc):
    test_folder = "LV_HolzapfelOgden_active"
    run_with_reference(base_folder, test_folder, fields, n_proc)

@skip_if_no_trilinos
def test_LV_HolzapfelOgden_active_trilinos_ml(n_proc):
    test_folder = "LV_HolzapfelOgden_active_trilinos_ml"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_LV_HolzapfelOgden_passive(n_proc):
    test_folder = "LV_HolzapfelOgden_passive"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_LV_HolzapfelOgden_prestrain(n_proc):
    folder = "LV_HolzapfelOgden_prestrain"
    prestrain_fields = ["Cauchy_stress", "Def_grad", "Displacement",
                        "Jacobian", "Stress", "VonMises_stress"]

    prestrain_folder = os.path.join(folder, "1-prestrain")
    run_with_reference(base_folder, prestrain_folder, prestrain_fields,
                       n_proc, 3, check_time_value=False,
                       cell_fields=["Prestrain_F_g" + str(g) for g in range(4)])

    forward_folder = os.path.join(folder, "2-forward")
    run_with_reference(base_folder, forward_folder, prestrain_fields,
                       n_proc, 3)

def test_LV_HolzapfelOgden_passive_CANN(n_proc):
    test_folder = "LV_HolzapfelOgden_passive_CANN"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_LV_CANN_artery_material_model(n_proc):
    test_folder = "LV_CANN_artery_material_model"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_LV_HolzapfelOgdenModifiedAnisotropy_passive(n_proc):
    test_folder = "LV_HolzapfelOgdenModifiedAnisotropy_passive"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_block_compression(n_proc):
    test_folder = "block_compression"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_block_compression_prestress(n_proc):
    test_folder = "block_compression_prestress"
    prestress_fields = [
        "Cauchy_stress",
        "Displacement",
        "Stress",
        "VonMises_stress",
    ]
    run_with_reference(base_folder, test_folder, prestress_fields, n_proc)

def test_block_compression_CANN(n_proc):
    test_folder = "block_compression_CANN"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_directionally_distributed_active_stress(n_proc):
    test_folder = "directionally_distributed_active_stress"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_quadratic_tet10(n_proc):
    """Thick-walled cylinder with TET10 elements whose mid-edge nodes lie on
    the curved lumen and outer surfaces: the stress-type outputs are
    interpolated from the corner nodes to the mid-edge nodes."""
    test_folder = "quadratic_tet10"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=2)

def test_quadratic_tet10_vessel(n_proc):
    """The quadratic_tet10 setup on the curved TET10 vessel mesh of
    fluid/quadratic_tet10: the follower pressure load is evaluated at the
    Gauss points of the curved wall faces, with the outward normal there."""
    test_folder = "quadratic_tet10_vessel"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=2)

def test_robin(n_proc):
    test_folder = "robin"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_spatially_variable_robin(n_proc):
    test_folder = "spatially_variable_robin"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=2)

def test_LV_NeoHookean_passive(n_proc):
    test_folder = "LV_NeoHookean_passive"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=5)
    
def test_LV_NeoHookean_passive_genBC(n_proc):
    test_folder = "LV_NeoHookean_passive_genBC"

    # Remove old genBC output
    os.chdir(os.path.join("cases", base_folder, test_folder))
    for name in ["AllData", "InitialData", "GenBC.int"]:
        if os.path.isfile(name):
            os.remove(name)

    # Compile genBC
    os.chdir("genBC_svMultiPhysics")
    subprocess.run(["make", "clean"], check=True)
    subprocess.run(["make"], check=True)

    # Change back to original directory
    os.chdir("../../../../")

    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=3)

def test_LV_NeoHookean_passive_sv0D(n_proc):
    test_folder = "LV_NeoHookean_passive_sv0D"

    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=3)

def test_LV_NeoHookean_passive_sv0D_cap(n_proc):
    test_folder = "LV_NeoHookean_passive_sv0D_cap"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=3)

@skip_if_no_trilinos
def test_LV_NeoHookean_passive_sv0D_cap_trilinos(n_proc):
    test_folder = "LV_NeoHookean_passive_sv0D_cap_trilinos"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=3)

def test_tensile_adventitia_Guccione_active(n_proc):
    test_folder = "tensile_adventitia_Guccione_active"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=2)

def test_tensile_adventitia_Newtonian_viscosity(n_proc):
    test_folder = "tensile_adventitia_Newtonian_viscosity"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=1)

def test_tensile_adventitia_Potential_viscosity(n_proc):
    test_folder = "tensile_adventitia_Potential_viscosity"
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max=1)

def test_uniaxial_block_stretch(n_proc):
    test_folder = "uniaxial_block_stretch"
    run_with_reference(base_folder, test_folder, ["Fiber_stretch", "Fiber_stretch_rate"], n_proc, t_max=100)