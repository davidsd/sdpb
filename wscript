import os, subprocess

# Include and library paths are searched in this order
external_packages = ['cxx17', 'gmpxx', 'mpfr', 'boost', 'elemental', 'libxml2', 'rapidjson', 'libarchive', 'flint',
                     'cblas']


def options(opt):
    opt.load(['compiler_cxx', 'gnu_dirs'])
    opt.load(
        ['cxx17', 'boost', 'gmpxx', 'mpfr', 'mpsolve', 'elemental', 'libxml2', 'rapidjson', 'libarchive', 'cblas',
         'flint'],
        tooldir='./waf-tools')
    opt.add_option('--no-install-library', action='store_true', default=False,
                   help="configure: ./waf install won't install libsdpb, its headers and sdpb.pc")


def configure(conf):
    if not 'CXX' in os.environ or os.environ['CXX'] == 'g++' or os.environ['CXX'] == 'icpc':
        conf.environ['CXX'] = 'mpicxx'

    conf.load(['compiler_cxx', 'gnu_dirs', 'cxx17', 'boost', 'gmpxx', 'mpfr', 'mpsolve',
               'elemental', 'libxml2', 'rapidjson', 'libarchive', 'cblas', 'flint'])
    conf.load('clang_compilation_database', tooldir='./waf-tools')
    conf.load('check_package_versions', tooldir='./waf-tools')
    # Some targets also use mpsolve, after all other packages
    conf.check_package_versions(external_packages + ['mpsolve'])

    conf.env.NO_INSTALL_LIBRARY = conf.options.no_install_library
    conf.env.git_version = subprocess.check_output('git describe --tags --always --dirty', universal_newlines=True,
                                                   shell=True).rstrip()


def write_version_header(task):
    task.outputs[0].write('#pragma once\n#define SDPB_VERSION_STRING "%s"\n' % task.env.git_version)


# Variables of the external packages that users of libsdpb need too
PKG_CONFIG_VARS = ['INCLUDES', 'DEFINES', 'CXXFLAGS', 'LIBPATH', 'LIB', 'STLIBPATH', 'STLIB', 'LINKFLAGS', 'RPATH']


def write_pkg_config(task):
    """sdpb.pc: compile and link flags for libsdpb and its dependencies, for users
    of the installed library (pkg-config --cflags --libs sdpb)."""
    env = task.env
    # sdpb.pc needs absolute directories; relative ones are taken from the source directory, as waf
    # does for include directories
    top = task.generator.bld.srcnode.abspath()

    def absolute(dirs):
        return [os.path.normpath(os.path.join(top, d)) for d in dirs]

    def without_repeated_dirs(flags):
        # Removes repeated directory flags only: a repeated -l, or a pair such as
        # -Wl,-Bstatic ... -Wl,-Bdynamic, can matter
        seen = set()
        result = []
        for flag in flags:
            if flag.startswith(('-I', '-L', '-Wl,-rpath,')):
                if flag in seen:
                    continue
                seen.add(flag)
            result.append(flag)
        return result

    cflags, libs = ['-I${includedir}'], ['-L${libdir}', '-lsdpb']
    # sdpb/sdpb_util/assert.hxx includes Boost.Stacktrace, which requires it on macOS (as in CMake's
    # SDPB::sdpb). SDPB's own build gets it from CXXFLAGS, see docs/site_installs/Apple_MacBook.md.
    if env.DEST_OS == 'darwin':
        cflags.append('-D_GNU_SOURCE')
    for package in external_packages:
        if package == 'cxx17':
            continue  # -std=c++17: users choose their standard, C++17 or later
        cflags += ['-I' + d for d in absolute(env['INCLUDES_' + package])]
        cflags += ['-D' + d for d in env['DEFINES_' + package]]
        cflags += env['CXXFLAGS_' + package]
        libs += ['-L' + d for d in absolute(env['LIBPATH_' + package] + env['STLIBPATH_' + package])]
        # Boost.Process: only the integration tests use it
        libs += ['-l' + lib for lib in env['LIB_' + package] + env['STLIB_' + package]
                 if not lib.startswith('boost_process')]
        libs += env['LINKFLAGS_' + package]
        # As for SDPB's own programs: dependencies outside system directories are found at run time
        libs += ['-Wl,-rpath,' + d for d in absolute(env['RPATH_' + package])]
    task.outputs[0].write('\n'.join([
        'prefix=' + env.PREFIX,
        'libdir=' + env.LIBDIR,
        'includedir=' + env.INCLUDEDIR,
        '',
        'Name: SDPB',
        'Description: SDPB, a semidefinite program solver (build with mpicxx, C++17 or later)',
        # For information only, e.g. 3.1.0-210-g17151b17: no version checks while the
        # interface may change in any release. git describe as of ./waf configure, as for
        # the programs' version (CMake's SDPB_VERSION is updated at every build)
        'Version: ' + env.git_version,
        'Cflags: ' + ' '.join(without_repeated_dirs(cflags)),
        'Libs: ' + ' '.join(without_repeated_dirs(libs)),
        '']))


def build(bld):
    # Generate build/generated/sdpb/sdpb_version.hxx before compiling anything
    bld(rule=write_version_header, target='generated/sdpb/sdpb_version.hxx', vars=['git_version'])
    bld.add_group()

    default_flags = ['-Wall', '-Wextra', '-Werror=return-type', '-O3', '-g']
    # libsdpb is position-independent code: users can also link it into shared libraries
    # (e.g. Python modules)
    library_flags = default_flags + ['-fPIC']
    default_defines = ['OMPI_SKIP_MPICXX']
    # Programs and tests link libsdpb
    use_packages = external_packages + ['sdpb_lib']
    default_includes = ['src', 'external', bld.bldnode.make_node('generated')]
    # The library doesn't use external/ (Catch2, for the tests), as in CMake
    library_includes = ['src', bld.bldnode.make_node('generated')]
    program_includes = default_includes + ['apps']

    bld.objects(source=['src/sdpb/sdpb_util/Archive_Reader.cxx',
                        'src/sdpb/sdpb_util/Boost_Float.cxx',
                        'src/sdpb/sdpb_util/copy_matrix.cxx',
                        'src/sdpb/sdpb_util/Environment.cxx',
                        'src/sdpb/sdpb_util/memory_estimates.cxx',
                        'src/sdpb/sdpb_util/Memory_Tracker.cxx',
                        'src/sdpb/sdpb_util/Mesh.cxx',
                        'src/sdpb/sdpb_util/Proc_Meminfo.cxx',
                        'src/sdpb/sdpb_util/bigint_shared_memory/blas_jobs/Blas_Job_Cost.cxx',
                        'src/sdpb/sdpb_util/bigint_shared_memory/fmpz/Fmpz_BigInt.cxx',
                        'src/sdpb/sdpb_util/bigint_shared_memory/fmpz/Fmpz_Matrix.cxx',
                        'src/sdpb/sdpb_util/bigint_shared_memory/fmpz/Fmpz_Comb.cxx',
                        'src/sdpb/sdpb_util/bigint_shared_memory/fmpz/residues.cxx',
                        'src/sdpb/sdpb_util/block_mapping/Abstract_Block_Info.cxx',
                        'src/sdpb/sdpb_util/block_mapping/Block_Mapping.cxx',
                        'src/sdpb/sdpb_util/Timers/Scoped_Timer.cxx',
                        'src/sdpb/sdpb_util/Timers/Timer.cxx',
                        'src/sdpb/sdpb_util/Timers/Timers.cxx'],
                target='sdpb_util',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    sdp_solve_sources = ['src/sdpb/sdp_solve/Solver_Parameters/Memory_Limit.cxx',
                         'src/sdpb/sdp_solve/Solver_Parameters/Solver_Parameters.cxx',
                         'src/sdpb/sdp_solve/Block_Info/Block_Info.cxx',
                         'src/sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.cxx',
                         'src/sdpb/sdp_solve/SDP/SDP.cxx',
                         'src/sdpb/sdp_solve/SDP/read_normalization.cxx',
                         'src/sdpb/sdp_solve/SDP/read_objectives.cxx',
                         'src/sdpb/sdp_solve/SDP/assign_bilinear_bases_dist.cxx',
                         'src/sdpb/sdp_solve/SDP/read_block_data/read_block_data.cxx',
                         'src/sdpb/sdp_solve/SDP/read_block_data/SDP_Block_Data.cxx',
                         'src/sdpb/sdp_solve/SDP/set_bases_blocks.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/save_checkpoint.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/load_checkpoint/load_checkpoint.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/SDP_Solver.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/run.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/constraint_matrix_weighted_sum.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_dual_residues_and_error.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_primal_residues_and_error_P_Ax_X.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_primal_residues_and_error_p_b_Bx.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_objectives.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_bilinear_pairings.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_A_X_inv.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_A_Y.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_feasible_and_termination.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/print_header.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/print_iteration.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/step.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/initialize_schur_complement_solver.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/compute_schur_complement.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/compute_Q.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context/BigInt_Shared_Memory_Syrk_Context.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context/bigint_syrk_blas.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context/clear_residues.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context/compute_block_residues.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context/get_blas_job_schedule.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context/restore_and_reduce.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/blas_jobs/Blas_Job.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/blas_jobs/create_blas_job_schedule.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/Bigint_Syrk_Config.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/compute_search_direction/compute_search_direction.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/compute_search_direction/compute_schur_RHS.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/compute_search_direction/solve_schur_complement_equation.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver_Terminate_Reason.cxx',
                         'src/sdpb/sdp_solve/Write_Solution.cxx']

    bld.objects(source=sdp_solve_sources,
                target='sdp_solve',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    sdpa_solve_sources = ['src/sdpb/sdpa_solve/SDP.cxx',
                          'src/sdpb/sdpa_solve/Block_Info.cxx',
                          'src/sdpb/sdpa_solve/parse_sdpa/parse_sdpa.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/save_checkpoint.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/print_header.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/compute_dual_residues_and_error.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/compute_S.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/Solver_Run_Config.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/compute_search_direction.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/Initialize_P_Config.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/Initialize_P_Context.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/step.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/bigint_trmm/blas_jobs/Blas_Job.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/step/bigint_trmm/blas_jobs/create_blas_job_schedule.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/run.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/compute_primal_residues_and_error.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/print_iteration.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/run/compute_objectives.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/load_checkpoint/load_checkpoint.cxx',
                          'src/sdpb/sdpa_solve/SDP_Solver/SDP_Solver.cxx']

    bld.objects(source=sdpa_solve_sources,
                target='sdpa_solve',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    solve_sources = ['src/sdpb/solve/SDPB_Parameters.cxx',
                     'src/sdpb/solve/Solution.cxx',
                     'src/sdpb/solve/solve.cxx']

    bld.objects(source=solve_sources,
                target='solve',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    # SDPB executable
    bld.program(source=['apps/sdpb/main.cxx',
                        'apps/sdpb/SDPB_App_Parameters.cxx'],
                target='sdpb',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages + ['mpsolve']
                )

    pmp2sdp_sources = ['src/sdpb/pmp2sdp/Dual_Constraint_Group/Dual_Constraint_Group.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/sample_bilinear_basis.cxx',
                       'src/sdpb/pmp2sdp/Output_SDP/Output_SDP.cxx',
                       'src/sdpb/pmp2sdp/write_block_data.cxx',
                       'src/sdpb/pmp2sdp/write_block_info_json.cxx',
                       'src/sdpb/pmp2sdp/write_objectives_json.cxx',
                       'src/sdpb/pmp2sdp/write_normalization_json.cxx',
                       'src/sdpb/pmp2sdp/write_sdp.cxx',
                       'src/sdpb/pmp2sdp/write_control_json.cxx',
                       'src/sdpb/pmp2sdp/Archive_Writer.cxx',
                       'src/sdpb/pmp2sdp/Archive_Entry.cxx',
                       'src/sdpb/pmp2sdp/Pmp2sdp_Parameters.cxx',
                       'src/sdpb/pmp2sdp/pmp2sdp.cxx'
                       ]

    bld.objects(source=pmp2sdp_sources,
                target='pmp2sdp_lib',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)
    bld.program(source=['apps/pvm2sdp/main.cxx',
                        'apps/pvm2sdp/parse_command_line.cxx'],
                target='pvm2sdp',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    pmp_sources = ['src/sdpb/pmp/Polynomial_Vector_Matrix.cxx',
                   'src/sdpb/pmp/convert/sample_points.cxx',
                   'src/sdpb/pmp/convert/sample_scalings.cxx',
                   'src/sdpb/pmp/convert/bilinear_basis/bilinear_basis.cxx']

    bld.objects(source=pmp_sources,
                target='pmp',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    pmp_read_sources = ['src/sdpb/pmp_read/collect_files_expanding_nsv.cxx',
                        'src/sdpb/pmp_read/File_PMP_Source.cxx',
                        'src/sdpb/pmp_read/read_nsv_file_list.cxx',
                        'src/sdpb/pmp_read/read_polynomial_matrix_program.cxx',
                        'src/sdpb/pmp_read/read_json/read_json.cxx',
                        'src/sdpb/pmp_read/read_json/Json_PMP_Parser.cxx',
                        'src/sdpb/pmp_read/read_mathematica/read_mathematica.cxx',
                        'src/sdpb/pmp_read/read_mathematica/parse_SDP/parse_SDP.cxx',
                        'src/sdpb/pmp_read/read_mathematica/parse_SDP/parse_matrices.cxx',
                        'src/sdpb/pmp_read/read_mathematica/parse_SDP/parse_number.cxx',
                        'src/sdpb/pmp_read/read_mathematica/parse_SDP/parse_polynomial.cxx',
                        'src/sdpb/pmp_read/read_mathematica/parse_SDP/parse_matrix/parse_matrix.cxx',
                        'src/sdpb/pmp_read/read_mathematica/parse_SDP/parse_matrix/parse_damped_rational.cxx',
                        'src/sdpb/pmp_read/read_xml/read_xml.cxx',
                        'src/sdpb/pmp_read/read_xml/Xml_Parser/on_start_element.cxx',
                        'src/sdpb/pmp_read/read_xml/Xml_Parser/on_end_element.cxx',
                        'src/sdpb/pmp_read/read_xml/Xml_Parser/on_characters.cxx',
                        ]

    bld.objects(source=pmp_read_sources,
                target='pmp_read',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    # libsdpb: the library parts above, as one library
    bld(features='cxx cxxstlib',
        target='sdpb',
        name='sdpb_lib',
        use=external_packages + ['sdpb_util', 'pmp', 'pmp2sdp_lib', 'pmp_read', 'sdp_solve', 'sdpa_solve', 'solve'],
        install_path=None if bld.env.NO_INSTALL_LIBRARY else '${LIBDIR}')
    if not bld.env.NO_INSTALL_LIBRARY:
        # Installed headers: sdpb/pmp/Polynomial_Matrix_Program.hxx,
        # sdpb/pmp2sdp/Output_SDP/Output_SDP.hxx, sdpb/pmp2sdp/write_sdp.hxx,
        # sdpb/pmp2sdp/pmp2sdp.hxx, sdpb/pmp_read/pmp_read.hxx,
        # sdpb/sdp_solve/sdp_solve.hxx, sdpb/sdpb_util/Environment.hxx,
        # sdpb/sdpb_util/Timers/Timers.hxx and the headers they include. The same as the
        # CMake list (sdpb_installed_headers): dev/check_installed_headers.py checks both.
        installed_headers = [
            'src/sdpb/pmp/Polynomial.hxx',
            'src/sdpb/pmp/Polynomial_Matrix_Program.hxx',
            'src/sdpb/pmp/Polynomial_Vector_Matrix.hxx',
            'src/sdpb/pmp2sdp/Block_File_Format.hxx',
            'src/sdpb/pmp2sdp/Dual_Constraint_Group.hxx',
            'src/sdpb/pmp2sdp/Output_SDP/Output_SDP.hxx',
            'src/sdpb/pmp2sdp/Pmp2sdp_Parameters.hxx',
            'src/sdpb/pmp2sdp/pmp2sdp.hxx',
            'src/sdpb/pmp2sdp/write_sdp.hxx',
            'src/sdpb/pmp_read/PMP_Source.hxx',
            'src/sdpb/pmp_read/pmp_read.hxx',
            'src/sdpb/sdp_solve/Block_Info.hxx',
            'src/sdpb/sdp_solve/Block_Matrix/Abstract_Block_Diagonal_Matrix.hxx',
            'src/sdpb/sdp_solve/Block_Matrix/Abstract_Block_Matrix.hxx',
            'src/sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.hxx',
            'src/sdpb/sdp_solve/Block_Matrix/Block_Matrix.hxx',
            'src/sdpb/sdp_solve/Block_Matrix/Block_Vector.hxx',
            'src/sdpb/sdp_solve/SDP.hxx',
            'src/sdpb/sdp_solve/SDP_Solver.hxx',
            'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/BigInt_Shared_Memory_Syrk_Context.hxx',
            'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/Bigint_Syrk_Config.hxx',
            'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/blas_jobs/Blas_Job.hxx',
            'src/sdpb/sdp_solve/SDP_Solver/run/bigint_syrk/blas_jobs/create_blas_job_schedule.hxx',
            'src/sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx',
            'src/sdpb/sdp_solve/Solver_Parameters.hxx',
            'src/sdpb/sdp_solve/Solver_Parameters/Memory_Limit.hxx',
            'src/sdpb/sdp_solve/Write_Solution.hxx',
            'src/sdpb/sdp_solve/read_text_block.hxx',
            'src/sdpb/sdp_solve/sdp_solve.hxx',
            'src/sdpb/sdpb_util/Boost_Float.hxx',
            'src/sdpb/sdpb_util/Damped_Rational.hxx',
            'src/sdpb/sdpb_util/Environment.hxx',
            'src/sdpb/sdpb_util/Shared_Window_Array.hxx',
            'src/sdpb/sdpb_util/Simple_Matrix.hxx',
            'src/sdpb/sdpb_util/Timers/Timer.hxx',
            'src/sdpb/sdpb_util/Timers/Timers.hxx',
            'src/sdpb/sdpb_util/Verbosity.hxx',
            'src/sdpb/sdpb_util/assert.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/Array_Residues_Window.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/Matrix_Residues_Window.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/Vertical_Block_Matrix_Residues_Window.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/blas_jobs/Blas_Job_Cost.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/blas_jobs/Blas_Job_Schedule.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/blas_jobs/LPT_scheduling.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/fmpz/Fmpz_BigInt.hxx',
            'src/sdpb/sdpb_util/bigint_shared_memory/fmpz/Fmpz_Comb.hxx',
            'src/sdpb/sdpb_util/block_mapping/Abstract_Block_Info.hxx',
            'src/sdpb/sdpb_util/block_mapping/Block_Cost.hxx',
            'src/sdpb/sdpb_util/block_mapping/Block_Map.hxx',
            'src/sdpb/sdpb_util/block_mapping/Block_Mapping.hxx',
            'src/sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx',
            'src/sdpb/sdpb_util/block_mapping/MPI_Group_Wrapper.hxx',
            'src/sdpb/sdpb_util/boost_serialization.hxx',
            'src/sdpb/sdpb_util/flint.hxx',
            'src/sdpb/sdpb_util/memory_estimates.hxx',
            'src/sdpb/sdpb_util/ostream/ostream_vector.hxx']
        bld.install_files('${INCLUDEDIR}', installed_headers, cwd=bld.path.find_dir('src'), relative_trick=True)
        bld(rule=write_pkg_config, target='sdpb.pc', vars=['PREFIX', 'LIBDIR', 'INCLUDEDIR', 'git_version', 'DEST_OS'] +
            ['%s_%s' % (var, package) for package in external_packages for var in PKG_CONFIG_VARS],
            install_path='${LIBDIR}/pkgconfig')

    bld.program(source=['apps/sdp2input/main.cxx'],
                target='sdp2input',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    bld.program(source=['apps/pmp2sdp/main.cxx',
                        'apps/pmp2sdp/Pmp2sdp_App_Parameters/Pmp2sdp_App_Parameters.cxx'
                        ],
                target='pmp2sdp',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    bld.program(source=['apps/outer_limits/main.cxx',
                        'apps/outer_limits/Function/eval/eval.cxx',
                        'apps/outer_limits/compute_optimal/compute_optimal.cxx',
                        'apps/outer_limits/compute_optimal/compute_y_transform.cxx',
                        'apps/outer_limits/compute_optimal/setup_constraints.cxx',
                        'apps/outer_limits/compute_optimal/find_new_points/find_new_points.cxx',
                        'apps/outer_limits/compute_optimal/find_new_points/eval_summed.cxx',
                        'apps/outer_limits/compute_optimal/find_new_points/get_new_points.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/load_checkpoint.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/Checkpoint_Parser/EndArray.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/Checkpoint_Parser/EndObject.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/Checkpoint_Parser/Key.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/Checkpoint_Parser/StartArray.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/Checkpoint_Parser/StartObject.cxx',
                        'apps/outer_limits/compute_optimal/load_checkpoint/Checkpoint_Parser/String.cxx',
                        'apps/outer_limits/compute_optimal/save_checkpoint.cxx',
                        'apps/outer_limits/read_points/read_points.cxx',
                        'apps/outer_limits/read_function_blocks/read_function_blocks.cxx',
                        'apps/outer_limits/Outer_Parameters.cxx'
                        ],
                target='outer_limits',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages + ['mesh']
                )

    bld.program(source=['apps/approx_objective/main.cxx',
                        'apps/approx_objective/Approx_Parameters.cxx',
                        'apps/approx_objective/Axpy.cxx',
                        'apps/approx_objective/setup_solver.cxx',
                        'apps/approx_objective/write_solver_state.cxx',
                        'apps/approx_objective/Approx_Objective/Approx_Objective.cxx',
                        'apps/approx_objective/Approx_Objective/compute_dx_dy.cxx',
                        'apps/approx_objective/linear_approximate_objectives.cxx',
                        'apps/approx_objective/quadratic_approximate_objectives.cxx'
                        ],
                target='approx_objective',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    bld.program(source=['apps/pmp2functions/main.cxx',
                        'apps/pmp2functions/Pmp2functions_Parameters.cxx',
                        'apps/pmp2functions/write_functions.cxx'],
                target='pmp2functions',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    bld.program(source=['apps/spectrum/main.cxx',
                        'apps/spectrum/handle_arguments.cxx',
                        'apps/spectrum/read_c_minus_By.cxx',
                        'apps/spectrum/read_pmp_info.cxx',
                        'apps/spectrum/read_x.cxx',
                        'apps/spectrum/set_default_parameters.cxx',
                        'apps/spectrum/write_profiling.cxx',
                        'apps/spectrum/compute_spectrum/compute_spectrum.cxx',
                        'apps/spectrum/compute_spectrum/find_zeros.cxx',
                        'apps/spectrum/compute_spectrum/mpsolve.cxx',
                        'apps/spectrum/write_spectrum/write_spectrum.cxx',
                        'apps/spectrum/write_spectrum/write_file.cxx'],
                target='spectrum',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages + ['mpsolve']
                )

    bld.program(source=['external/catch2/catch_amalgamated.cpp',
                        'test/src/integration_tests/main.cxx',
                        'test/src/integration_tests/util/Float.cxx',
                        'test/src/integration_tests/util/diff_outer_limits.cxx',
                        'test/src/integration_tests/util/diff_sdp.cxx',
                        'test/src/integration_tests/util/diff_sdpb_out.cxx',
                        'test/src/integration_tests/util/diff_spectrum.cxx',
                        'test/src/integration_tests/util/Parse_SDP.cxx',
                        'test/src/integration_tests/util/process.cxx',
                        'test/src/integration_tests/util/Test_Case_Runner.cxx',
                        'test/src/integration_tests/cases/approx_objective.test.cxx',
                        'test/src/integration_tests/cases/end-to-end.test.cxx',
                        'test/src/integration_tests/cases/outer_limits.test.cxx',
                        'test/src/integration_tests/cases/pmp2sdp.test.cxx',
                        'test/src/integration_tests/cases/SDPLIB.test.cxx',
                        'test/src/integration_tests/cases/sdpb.test.cxx'],
                target='integration_tests',
                install_path=None,
                cxxflags=default_flags,
                defines=default_defines + ['CATCH_AMALGAMATED_CUSTOM_MAIN'],
                use=use_packages,
                # Boost.DLL needs libdl for glibc < 2.34
                lib=['dl'],
                includes=program_includes + ['test/src']
                )
    bld.program(source=['external/catch2/catch_amalgamated.cpp',
                        'test/src/unit_tests/main.cxx',
                        'test/src/unit_tests/cases/Boost_Float.test.cxx',
                        'test/src/unit_tests/cases/Environment.test.cxx',
                        'test/src/unit_tests/cases/LPT_scheduling.test.cxx',
                        'test/src/unit_tests/cases/Matrix_Normalizer.test.cxx',
                        'test/src/unit_tests/cases/Memory_Tracker.test.cxx',
                        'test/src/unit_tests/cases/PMP_Source.test.cxx',
                        'test/src/unit_tests/cases/Solver_Parameters.test.cxx',
                        'test/src/unit_tests/cases/Timers.test.cxx',
                        'test/src/unit_tests/cases/block_data_serialization.test.cxx',
                        'test/src/unit_tests/cases/block_mapping.test.cxx',
                        'test/src/unit_tests/cases/boost_serialization.test.cxx',
                        'test/src/unit_tests/cases/calculate_matrix_square.test.cxx',
                        'test/src/unit_tests/cases/copy_matrix.test.cxx',
                        'test/src/unit_tests/cases/create_blas_job_schedule.test.cxx',
                        'test/src/unit_tests/cases/json.test.cxx',
                        'test/src/unit_tests/cases/pmp_sampling.test.cxx',
                        'test/src/unit_tests/cases/shared_window.test.cxx',
                        'test/src/unit_tests/cases/solve.test.cxx',
                        'test/src/unit_tests/cases/trsm_large.test.cxx',
                        'test/src/unit_tests/cases/z_normalization.test.cxx'],
                target='unit_tests',
                install_path=None,
                cxxflags=default_flags,
                defines=default_defines + ['CATCH_AMALGAMATED_CUSTOM_MAIN'],
                use=use_packages,
                includes=program_includes + ['test/src']
                )
