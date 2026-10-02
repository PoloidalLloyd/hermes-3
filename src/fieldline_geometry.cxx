#include "../include/fieldline_geometry.hxx"
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/mesh.hxx>
#include <bout/field_factory.hxx>
#include <cmath>

using bout::globals::mesh;

/**
 * @brief Calculates the parallel length lpar along the field line.
 * @details
 * The parallel length is calculated by integrating along the poloidal direction.
 * This function calculates the parallel distance from the upstream boundary
 * for each cell in the simulation domain.
 * @return Field3D containing the parallel length.
 */
Field3D calculate_Lpar() {
    // Get lpar
    const int MYPE = BoutComm::rank();   // Current rank of the processor
    const int NPES = BoutComm::size();    // Total number of processors
    const int NYPE = NPES / mesh->getNXPE();    // Number of processors in the Y direction
    Coordinates *coord = mesh->getCoordinates(); // Get the coordinates object from the mesh
    Field3D lpar{0.0}; // Initialize the parallel length field with 0.0

    BoutReal offset = 0;   // Offset to ensure ylow domain boundary starts at 0. This is needed
                           // because the integration starts at the first cell center, not the boundary.
    auto dy = coord->dy;  // Get the poloidal cell width
    lpar(0,0,0) = 0.5 * dy(0,0,0);  // Initialize lpar at the first cell center
                                   // The parallel length at the first cell center is half of the cell width.
    for (int id = 0; id <= NYPE-1; ++id) {   // Iterate through each processor in the poloidal direction
        for (int j = 0; j <= mesh->LocalNy; ++j) {  // Iterate through each cell in the local poloidal domain
            if (j > 0) {
                // Calculate lpar at the current cell center by adding the average of the current
                // and previous cell widths to the previous lpar value. This is a simple trapezoidal rule.
                lpar(0, j, 0) = lpar(0, j-1, 0) + 0.5 * dy(0, j-1, 0) + 0.5 * dy(0, j, 0);
            }
        }
        mesh->communicate(lpar);  // Communicate lpar values across guard cells.
                                 // This is necessary to ensure that the lpar calculation
                                 // is consistent across processors, as the integration is
                                 // performed in a loop over processors.
        if (MYPE == 0) {
            offset = (lpar(0,1,0) + lpar(0,2,0)) / 2;  // Calculate the offset at the first processor (MYPE == 0).
                                                     // The offset is the average of lpar at the second and third cell centers.
        }
    }
    MPI_Bcast(&offset, 1, MPI_DOUBLE, 0, BoutComm::get());  // Broadcast the offset to all processors.
                                                         // This ensures that all processors have the same offset value.
    lpar -= offset;  // Subtract the offset from lpar. This ensures that lpar is 0 at the ylow boundary.

    return lpar;  // Return the calculated parallel length field.
}

/**
 * @brief Constructor for the FieldlineGeometry component.
 * @param name The name of the component.
 * @param options Options for the component.
 * @param solver Pointer to the solver.
 * @details
 * This constructor initializes the FieldlineGeometry component.
 * It calculates and stores various geometric quantities such as the parallel length,
 * magnetic field components, flux expansion, and cell dimensions.
 */
 FieldlineGeometry::FieldlineGeometry(std::string name, Options& options, Solver*)
    : NamedComponent(name, {readWrite("fieldline_geometry_cell_side_area"),
                 readWrite("fieldline_geometry_cell_volume")}) {
    Options& geo_options = options["fieldline_geometry"];
    const Options& mesh_options = options["mesh"];
    const Options& units = options["units"];
    BoutReal Lnorm = get<BoutReal>(units["meters"]);
    BoutReal Bnorm = get<BoutReal>(units["Tesla"]);

    Coordinates *coord = mesh->getCoordinates();
    lpar = calculate_Lpar() / Lnorm;

    // Allocate memory for the fields
    lambda_int.allocate();
    fieldline_radius.allocate();
    poloidal_magnetic_field.allocate();
    toroidal_magnetic_field.allocate();
    total_magnetic_field.allocate();
    pitch_angle.allocate();

    // get poloidal_magnetic_field from grid file or input file
    if (mesh->sourceHasVar("poloidal_magnetic_field")) {
        //output.write("Reading poloidal_magnetic_field from grid file\n");
        mesh->get(poloidal_magnetic_field, "poloidal_magnetic_field");
        poloidal_magnetic_field /= Bnorm;
    } else {
        output.write("Generating poloidal_magnetic_field from expression\n");
        std::string poloidal_magnetic_field_str = geo_options["poloidal_magnetic_field"]
            .doc("Function for the poloidal magnetic field strength Bpol [T].")
            .as<std::string>();
        FieldGeneratorPtr poloidal_magnetic_field_function = FieldFactory::get()->parse(poloidal_magnetic_field_str, &geo_options);
        
        BOUT_FOR(i, lpar.getRegion("RGN_ALL")) {
            poloidal_magnetic_field[i] = poloidal_magnetic_field_function->generate(bout::generator::Context().set("lpar", lpar[i] * Lnorm)) / Bnorm;
        }
    }

    // get fieldline_radius from grid file or input file
    if (mesh->sourceHasVar("fieldline_radius")) {
        //output.write("Reading fieldline_radius from grid file\n");
        mesh->get(fieldline_radius, "fieldline_radius");
        fieldline_radius /= Lnorm;
    } else {
        //output.write("Generating fieldline_radius from expression\n");
        std::string fieldline_radius_str = geo_options["fieldline_radius"]
            .doc("Function for the fieldline major radius R [m].")
            .as<std::string>();
        FieldGeneratorPtr fieldline_radius_function = FieldFactory::get()->parse(fieldline_radius_str, &geo_options);
        
        BOUT_FOR(i, lpar.getRegion("RGN_ALL")) {
            fieldline_radius[i] = fieldline_radius_function->generate(bout::generator::Context().set("lpar", lpar[i] * Lnorm)) / Lnorm;
        }
    }

    // get lambda_int from grid file or input file
    if (mesh->sourceHasVar("lambda_int")) {
        //output.write("Reading lambda_int from grid file\n");
        mesh->get(lambda_int, "lambda_int");
        lambda_int /= Lnorm;
    } else {
        //output.write("Generating lambda_int from expression\n");
        std::string lambda_int_str = geo_options["lambda_int"]
            .doc("Function for the integral heat flux width lambda_int = lambda_q + 1.64 S [m].")
            .as<std::string>();
        FieldGeneratorPtr lambda_int_function = FieldFactory::get()->parse(lambda_int_str, &geo_options);
        
        BOUT_FOR(i, lpar.getRegion("RGN_ALL")) {
            lambda_int[i] = lambda_int_function->generate(bout::generator::Context().set("lpar", lpar[i] * Lnorm)) / Lnorm;}
    }


    // Determine toroidal_magnetic_field
    bool compute_B_from_R = geo_options["compute_Btor_from_R"]
        .doc("Compute Btor = B_tor,upstream * R_upstream / R if true, or else use the grid value or input file function for toroidal_magnetic_field")
        .withDefault<bool>(true);

    if (compute_B_from_R) {
        geo_options["toroidal_magnetic_field"].setConditionallyUsed();
        BoutReal upstream_toroidal_magnetic_field = geo_options["upstream_toroidal_magnetic_field"]
            .doc("Upstream toroidal magnetic field strength Btor,u [T]")
            .as<BoutReal>();
        toroidal_magnetic_field = (upstream_toroidal_magnetic_field / Bnorm) * 
                                  fieldline_radius(0, mesh->ystart, 0) / fieldline_radius;
    } else {
        geo_options["upstream_toroidal_magnetic_field"].setConditionallyUsed();
        if (mesh->sourceHasVar("toroidal_magnetic_field")) {
            //output.write("Reading toroidal_magnetic_field from grid file\n");
            mesh->get(toroidal_magnetic_field, "toroidal_magnetic_field");
            toroidal_magnetic_field /= Bnorm;
        } else {
            //output.write("Generating toroidal_magnetic_field from expression\n");
            std::string toroidal_magnetic_field_str = geo_options["toroidal_magnetic_field"]
                .doc("Function for the toroidal magnetic field strength Btor [T].")
                .as<std::string>();
            FieldGeneratorPtr toroidal_magnetic_field_function = 
                FieldFactory::get()->parse(toroidal_magnetic_field_str, &geo_options);
            
            BOUT_FOR(i, lpar.getRegion("RGN_ALL")) {
                toroidal_magnetic_field[i] = toroidal_magnetic_field_function->generate(
                    bout::generator::Context().set("lpar", lpar[i] * Lnorm)) / Bnorm;
            }
        }
    }


    // Calculate derived quantities
    total_magnetic_field = sqrt(toroidal_magnetic_field*toroidal_magnetic_field + 
                                poloidal_magnetic_field*poloidal_magnetic_field);
    pitch_angle = poloidal_magnetic_field / total_magnetic_field;
    transport_broadening = lambda_int / lambda_int(0, mesh->ystart, 0);
    flux_expansion = pitch_angle(0, mesh->ystart, 0) / pitch_angle;

    Field3D effective_magnetic_field_strength = total_magnetic_field / transport_broadening;

    // 1D grids have no Bxy. Write the physical |B| so operators that need it
    // (ion viscosity: eta/Bxy, sqrt(B), Grad_par(log B)) stay finite.
    // Poisoning Bxy with NaN was a tripwire and crashes braginskii_ion_viscosity.
    for (int j = 0; j < mesh->LocalNy; ++j) {
        coord->Bxy(0, j) = total_magnetic_field(0, j, 0);
        if ((j >= mesh->ystart) && (j <= mesh->yend)) {
            coord->J(0, j) = 1 / effective_magnetic_field_strength(0, j, 0) / Lnorm;
        }
    }

    Field3D dlpar = Field3D(coord->dy) / Lnorm;
    flux_tube_width = lambda_int * flux_expansion;
    cell_poloidal_length = dlpar * pitch_angle;
    cell_side_area = cell_poloidal_length * 2.0 * PI * fieldline_radius;
    cell_volume = cell_side_area * flux_tube_width;

    diagnose = geo_options["diagnose"]
                    .doc("Output additional diagnostics?")
                    .withDefault<bool>(false);
}

void FieldlineGeometry::transform_impl(GuardedOptions& state) {

    // Publish geometry fields into the simulation state so other components can use them
    // during their `transform()` calls.
    //
    // Note: `outputVars()` is called later (typically only when writing output), so it is
    // not suitable for providing fields needed by other components at runtime.
    set(state[std::string("fieldline_geometry_cell_side_area")], cell_side_area);
    set(state[std::string("fieldline_geometry_cell_volume")], cell_volume);
}

/**
 * @brief Output variables to the state.
 * @param state Options containing the state.
 * @details
 * This method adds the calculated geometric variables to the output state,
 * so that they can be used by other components or output to files.
 */
void FieldlineGeometry::outputVars(Options& state) {
    auto Lnorm = get<BoutReal>(state["rho_s0"]);  // Get the length normalization factor from the state
    auto Bnorm = get<BoutReal>(state["Bnorm"]);   // Get the magnetic field normalization factor from the state

    // Only output the variables if the diagnose option is true
    if (diagnose) {

        set_with_attrs(
            state[std::string("fieldline_geometry_lpar")], lpar,
            {
                {"units", "m"},
                {"conversion", Lnorm},
                {"long_name", "Parallel distance from upstream"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_lambda_int")], lambda_int,
            {
                {"units", "m"},
                {"conversion", Lnorm},
                {"long_name", "Flux tube radial width mapped upstream (lambda_q + 1.64S)"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_pitch_angle")], pitch_angle,
            {
                {"units", ""},
                {"long_name", "sin(theta) = Bpol/B"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_fieldline_radius")], fieldline_radius,
            {
                {"units", "m"},
                {"conversion", Lnorm},
                {"long_name", "Major radius of fieldline"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_poloidal_magnetic_field")], poloidal_magnetic_field,
            {
                {"units", "T"},
                {"conversion", Bnorm},
                {"long_name", "Poloidal magnetic field strength along fieldline"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_toroidal_magnetic_field")], toroidal_magnetic_field,
            {
                {"units", "T"},
                {"conversion", Bnorm},
                {"long_name", "Toroidal magnetic field strength along fieldline"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_total_magnetic_field")], total_magnetic_field,
            {
                {"units", "T"},
                {"conversion", Bnorm},
                {"long_name", "Magnetic field strength along fieldline"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_transport_broadening")], transport_broadening,
            {
                {"units", ""},
                {"long_name", "Flux tube broadening factor due to cross-field transport"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_flux_expansion")], flux_expansion,
            {
                {"units", ""},
                {"long_name", "Flux expansion"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_flux_tube_width")], flux_tube_width,
            {
                {"units", "m"},
                {"conversion", Lnorm},
                {"long_name", "Local flux tube radial width (lambda_q + 1.64S) * flux_expansion"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_cell_poloidal_length")], cell_poloidal_length,
            {
                {"units", "m"},
                {"conversion", Lnorm},
                {"long_name", "Poloidal length of cell (dl * Bpol / B)"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_cell_side_area")], cell_side_area,
            {
                {"units", "m^2"},
                {"conversion", Lnorm*Lnorm},
                {"long_name", "Poloidal length of cell times circumference"},
                {"source", "fieldline_geometry"}
            }
        );

        set_with_attrs(
            state[std::string("fieldline_geometry_cell_volume")], cell_volume,
            {
                {"units", "m^3"},
                {"conversion", Lnorm*Lnorm*Lnorm},
                {"long_name", "Poloidal length of cell times circumference times flux tube radial width"},
                {"source", "fieldline_geometry"}
            }
        );
    }
}