import os, subprocess

# Include and library paths are searched in this order
external_packages = ['cxx17', 'gmpxx', 'mpfr', 'boost', 'libxml2', 'rapidjson', 'libarchive', 'flint',
                     'cblas', 'tbb']


def options(opt):
    opt.load(['compiler_cxx', 'gnu_dirs'])
    opt.load(
        ['cxx17', 'boost', 'gmpxx', 'mpfr', 'mpsolve', 'elemental', 'libxml2', 'rapidjson', 'libarchive', 'cblas',
         'flint', 'tbb'],
        tooldir='./waf-tools')
    opt.add_option('--no-install-library', action='store_true', default=False,
                   help="configure: ./waf install won't install libsdpb, its headers and sdpb.pc")
    opt.add_option('--words', default='4 5 6 7 8 9 10 11 12 13 14 15 16 17 20 24 28',
                   help='configure: matrix kernel widths in 64-bit words, 4 through 28. L words cover '
                        'precisions up to 64*(L-1) bits. The default covers all up to 1728 bits')


def configure(conf):
    if not 'CXX' in os.environ or os.environ['CXX'] == 'g++' or os.environ['CXX'] == 'icpc':
        conf.environ['CXX'] = 'mpicxx'

    conf.load(['compiler_cxx', 'gnu_dirs', 'cxx17', 'boost', 'gmpxx', 'mpfr', 'mpsolve',
               'elemental', 'libxml2', 'rapidjson', 'libarchive', 'cblas', 'flint', 'tbb'])
    conf.load('clang_compilation_database', tooldir='./waf-tools')
    conf.load('check_package_versions', tooldir='./waf-tools')
    # Only spectrum and the tests use Elemental, and spectrum uses MPSolve.
    conf.check_package_versions(external_packages + ['elemental', 'mpsolve'])

    conf.env.SDPB_WORDS = sorted(set(int(words) for words in conf.options.words.split()))
    # The Schur guard words must fit the residue basis. See matrix/CMakeLists.txt.
    if not conf.env.SDPB_WORDS or conf.env.SDPB_WORDS[0] < 4 or conf.env.SDPB_WORDS[-1] > 28:
        conf.fatal('--words needs one or more matrix kernel widths from 4 through 28')
    # Vector kernels only on a suitable CPU
    conf.env.VECTOR_FLAGS = []
    if conf.check_cxx(msg='Checking for AVX2 and FMA', mandatory=False, execute=True, fragment="""
int main() { return !(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")); }
"""):
        # Without a processor to tune for, GCC 10 splits each unaligned
        # load and store of a vector in two.
        conf.env.VECTOR_FLAGS = ['-mavx2', '-mfma', '-mtune=native']
    conf.env.NO_INSTALL_LIBRARY = conf.options.no_install_library
    conf.env.git_version = subprocess.check_output('git describe --tags --always --dirty', universal_newlines=True,
                                                   shell=True).rstrip()


def write_version_header(task):
    task.outputs[0].write('#pragma once\n#define SDPB_VERSION_STRING "%s"\n' % task.env.git_version)


# The matrix kernels are compiled for these numbers of 64-bit words
def write_words_header(task):
    task.outputs[0].write('#pragma once\n#define SDPB_FOR_EACH_WORDS(M) '
                          + ' '.join('M(%d)' % words for words in task.env.SDPB_WORDS) + '\n')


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
    bld(rule=write_words_header, target='generated/sdpb_words.hxx', vars=['SDPB_WORDS'])
    bld.add_group()

    # -g1 is enough for the source locations in stack traces. See CMakeLists.txt
    default_flags = ['-Wall', '-Wextra', '-Werror=return-type', '-O3', '-g1']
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
                        'src/sdpb/sdpb_util/Cgroup_Memory.cxx',
                        'src/sdpb/sdpb_util/Environment.cxx',
                        'src/sdpb/sdpb_util/gather_bytes.cxx',
                        'src/sdpb/sdpb_util/Higher_Precision_Needed.cxx',
                        'src/sdpb/sdpb_util/Line_Input.cxx',
                        'src/sdpb/sdpb_util/memory_estimates.cxx',
                        'src/sdpb/sdpb_util/Memory_Tracker.cxx',
                        'src/sdpb/sdpb_util/Problem_Record.cxx',
                        'src/sdpb/sdpb_util/Proc_Meminfo.cxx',
                        'src/sdpb/sdpb_util/share_processors.cxx',
                        'src/sdpb/sdpb_util/block_mapping/Abstract_Block_Info.cxx',
                        'src/sdpb/sdpb_util/Timers/Scoped_Timer.cxx',
                        'src/sdpb/sdpb_util/Timers/Timer.cxx',
                        'src/sdpb/sdpb_util/Timers/Timers.cxx'],
                target='sdpb_util',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    # The instruction set is local to the matrix kernels. No debug information, see CMakeLists.txt
    matrix_flags = [flag for flag in library_flags if flag != '-g1'] + bld.env.VECTOR_FLAGS
    bld.objects(source=['src/sdpb/matrix/Cholesky_Factor.cxx',
                        'src/sdpb/matrix/Matrix.cxx',
                        'src/sdpb/matrix/Q_Cholesky.cxx',
                        'src/sdpb/matrix/Schur_Cholesky_Factor.cxx',
                        'src/sdpb/matrix/Staircase_Matrix.cxx',
                        'src/sdpb/matrix/kernels/parallel_for.cxx',
                        'src/sdpb/matrix/resources.cxx',
                        'src/sdpb/matrix/kernels/Residue_Basis.cxx'],
                target='sdpb_matrix',
                cxxflags=matrix_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)
    # Otherwise the compiler decides which products and sums are fused into one
    # rounding, and the last digits of the search direction depend on it
    bld.objects(source=['src/sdpb/matrix/centrality_correction.cxx'],
                target='sdpb_centrality_correction',
                cxxflags=matrix_flags + ['-ffp-contract=off'],
                defines=default_defines,
                includes=library_includes,
                use=external_packages)
    # Three source files, each compiled for every number of words that it needs
    matrix_words = [('sdpb_q_%d', 'src/sdpb/matrix/kernels/q/Q_System.cxx', bld.env.SDPB_WORDS),
                    ('sdpb_traces_%d', 'src/sdpb/matrix/kernels/sparse_traces.cxx', bld.env.SDPB_WORDS),
                    # Cholesky_Factor needs it for L words, a Guarded_Factor<L> for
                    # min_factor_words = 3 through L + L / 2 + 1
                    ('sdpb_factor_%d', 'src/sdpb/matrix/kernels/factor_and_invert.cxx',
                     sorted(set(k for words in bld.env.SDPB_WORDS
                                for k in range(3, words + words // 2 + 2))))]
    matrix_objects = []
    for target, source, numbers in matrix_words:
        for words in numbers:
            matrix_objects.append(target % words)
            bld.objects(source=[source],
                        target=target % words,
                        cxxflags=matrix_flags,
                        defines=default_defines + ['SDPB_WORDS_COMPILED=%d' % words],
                        includes=library_includes,
                        use=external_packages)

    sdp_solve_sources = ['src/sdpb/sdp_solve/Solver_Parameters/Memory_Limit.cxx',
                         'src/sdpb/sdp_solve/Solver_Parameters/Solver_Parameters.cxx',
                         'src/sdpb/sdp_solve/Block_Info/Block_Info.cxx',
                         'src/sdpb/sdp_solve/Block_Matrix/Block_Diagonal_Matrix.cxx',
                         'src/sdpb/sdp_solve/SDP/SDP.cxx',
                         'src/sdpb/sdp_solve/SDP/read_normalization.cxx',
                         'src/sdpb/sdp_solve/to_original_basis.cxx',
                         'src/sdpb/sdp_solve/save_checkpoint_in_original_basis.cxx',
                         'src/sdpb/sdp_solve/SDP/read_objectives.cxx',
                         'src/sdpb/sdp_solve/SDP/read_block_data/read_block_data.cxx',
                         'src/sdpb/sdp_solve/SDP/read_block_data/SDP_Block_Data.cxx',
                         'src/sdpb/sdp_solve/SDP/SDP_Working_Basis.cxx',
                         'src/sdpb/sdp_solve/SDP/combine_rows.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/save_checkpoint.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/load_checkpoint/load_checkpoint.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/SDP_Solver.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/run.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/constraint_matrix_weighted_sum.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_dual_residues_and_error.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_primal_residues_and_error_P_Ax_X.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_primal_residues_and_error_p_b_Bx.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_residues_by_terms.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_objectives.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_bilinear_pairings.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_A_X_inv.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_bilinear_pairings/compute_A_Y.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/compute_feasible_and_termination.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/optimality.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/iterations_json.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/print_header.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/print_iteration.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/step.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/Direction_Accuracy.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/Direction_Error.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/refine_point.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/remove_errors_where_solve_ends.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/initialize_schur_complement_solver.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/compute_schur_complement.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/initialize_schur_complement_solver/compute_Q.cxx',
                         'src/sdpb/sdp_solve/SDP_Solver/run/step/compute_search_direction/compute_direction_error.cxx',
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

    sdpa_solve_sources = [
        'src/sdpb/sdpa_solve/SDP.cxx',
        'src/sdpb/sdpa_solve/Block_Info.cxx',
        'src/sdpb/sdpa_solve/parse_sdpa/parse_sdpa.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/save_checkpoint.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/compute_dual_residues_and_error.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/step/compute_S.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/step/compute_search_direction.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/step/refine_point.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/step/step.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/run.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/compute_primal_residues_and_error.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/run/compute_objectives.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/load_checkpoint/load_checkpoint.cxx',
        'src/sdpb/sdpa_solve/SDP_Solver/SDP_Solver.cxx',
    ]
    bld.objects(source=sdpa_solve_sources,
                target='sdpa_solve',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    solve_sources = ['src/sdpb/solve/SDPB_App_Parameters.cxx',
                     'src/sdpb/solve/SDPB_Parameters.cxx',
                     'src/sdpb/solve/Loaded_SDP.cxx',
                     'src/sdpb/solve/Solution.cxx',
                     'src/sdpb/solve/launch.cxx',
                     'src/sdpb/solve/run_program.cxx',
                     'src/sdpb/solve/solve.cxx']

    # '--version' prints the version in mps/version.h. The library doesn't link to MPSolve.
    bld.env.INCLUDES_mpsolve_headers = bld.env.INCLUDES_mpsolve
    bld.objects(source=solve_sources,
                target='solve',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages + ['mpsolve_headers'])


    # SDPB executable
    bld.program(source=['apps/sdpb/main.cxx'],
                target='sdpb',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    bld.program(source=['apps/ope_oracle/Ellipsoid.cxx',
                        'apps/ope_oracle/main.cxx',
                        'apps/ope_oracle/replies.cxx'],
                target='ope_oracle',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    pmp2sdp_sources = ['src/sdpb/pmp2sdp/Archive_Entry.cxx',
                       'src/sdpb/pmp2sdp/Archive_Writer.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/Constraint_Matrix.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/Dual_Constraint_Group.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/Normalized_Polynomials.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/compute_initial_scale_log2.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/sample_bilinear_basis.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/sample_constraints.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/scale_degree_0_blocks.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/balance_encoding_scalings.cxx',
                       'src/sdpb/pmp2sdp/Dual_Constraint_Group/interpolate_to_encoding_points.cxx',
                       'src/sdpb/pmp2sdp/Matrix_Sizes.cxx',
                       'src/sdpb/pmp2sdp/Output_SDP/Output_SDP.cxx',
                       'src/sdpb/pmp2sdp/Output_SDP/convert_blocks.cxx',
                       'src/sdpb/pmp2sdp/Pmp2sdp_Parameters.cxx',
                       'src/sdpb/pmp2sdp/Block_Settings.cxx',
                       'src/sdpb/pmp2sdp/Reused_SDP.cxx',
                       'src/sdpb/pmp2sdp/SDP_Block_Writer.cxx',
                       'src/sdpb/pmp2sdp/SDP_Files.cxx',
                       'src/sdpb/pmp2sdp/apply_encoding_points.cxx',
                       'src/sdpb/pmp2sdp/convert_and_write_blocks.cxx',
                       'src/sdpb/pmp2sdp/working_basis/Working_Basis_Maker.cxx',
                       'src/sdpb/pmp2sdp/working_basis/Working_Basis.cxx',
                       'src/sdpb/pmp2sdp/working_basis/change_basis.cxx',
                       'src/sdpb/pmp2sdp/working_basis/change_to_working_basis.cxx',
                       'src/sdpb/pmp2sdp/working_basis/component_classes.cxx',
                       'src/sdpb/pmp2sdp/working_basis/gram_term.cxx',
                       'src/sdpb/pmp2sdp/working_basis/write_working_basis_files.cxx',
                       'src/sdpb/pmp2sdp/make_problem_record.cxx',
                       'src/sdpb/pmp2sdp/multimodular/blas_residues.cxx',
                       'src/sdpb/pmp2sdp/multimodular/multimodular_product.cxx',
                       'src/sdpb/pmp2sdp/output_paths.cxx',
                       'src/sdpb/pmp2sdp/pmp2sdp.cxx',
                       'src/sdpb/pmp2sdp/write_block_data.cxx',
                       'src/sdpb/pmp2sdp/write_block_info_json.cxx',
                       'src/sdpb/pmp2sdp/write_control_json.cxx',
                       'src/sdpb/pmp2sdp/write_normalization_json.cxx',
                       'src/sdpb/pmp2sdp/write_objectives_json.cxx',
                       'src/sdpb/pmp2sdp/write_pmp_info_json.cxx',
                       'src/sdpb/pmp2sdp/write_sdp.cxx',
                       'src/sdpb/pmp2sdp/write_to_zip.cxx']

    bld.objects(source=pmp2sdp_sources,
                target='pmp2sdp_lib',
                cxxflags=library_flags,
                defines=default_defines,
                includes=library_includes,
                use=external_packages)

    pmp_sources = ['src/sdpb/pmp/Polynomial_Vector_Matrix.cxx',
                   'src/sdpb/pmp/Closed_Interval.cxx',
                   'src/sdpb/pmp/convert/encoding_points.cxx',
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
                        'src/sdpb/pmp_read/collect_files_on_all_ranks.cxx',
                        'src/sdpb/pmp_read/File_PMP_Source.cxx',
                        'src/sdpb/pmp_read/read_nsv_file_list.cxx',
                        'src/sdpb/pmp_read/read_polynomial_matrix_program.cxx',
                        'src/sdpb/pmp_read/read_cbor.cxx',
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
                        'src/sdpb/pmp_read/read_xml/Xml_Parser/on_characters.cxx']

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
        use=external_packages + ['sdpb_util', 'sdpb_matrix', 'sdpb_centrality_correction'] + matrix_objects
            + ['pmp', 'pmp2sdp_lib', 'pmp_read', 'sdp_solve', 'sdpa_solve', 'solve'],
        install_path=None if bld.env.NO_INSTALL_LIBRARY else '${LIBDIR}')
    if not bld.env.NO_INSTALL_LIBRARY:
        # Installed headers: sdpb/pmp/Polynomial_Matrix_Program.hxx,
        # sdpb/pmp2sdp/Output_SDP/Output_SDP.hxx, sdpb/pmp2sdp/write_sdp.hxx,
        # sdpb/pmp2sdp/pmp2sdp.hxx, sdpb/pmp_read/pmp_read.hxx,
        # sdpb/sdpb_util/Environment.hxx, sdpb/sdpb_util/Timers/Timers.hxx,
        # sdpb/solve/run_program.hxx, sdpb/solve/solve.hxx and the headers they include. The same as the
        # CMake list (sdpb_installed_headers): dev/check_installed_headers.py checks both.
        installed_headers = [
            'src/sdpb/matrix/Matrix.hxx',
            'src/sdpb/matrix/Residues_Of.hxx',
            'src/sdpb/pmp/Polynomial.hxx',
            'src/sdpb/pmp/Polynomial_Matrix_Program.hxx',
            'src/sdpb/pmp/Polynomial_Vector_Matrix.hxx',
            'src/sdpb/pmp/Closed_Interval.hxx',
            'src/sdpb/pmp2sdp/Block_File_Format.hxx',
            'src/sdpb/pmp2sdp/Block_Settings.hxx',
            'src/sdpb/pmp2sdp/Dual_Constraint_Group.hxx',
            'src/sdpb/pmp2sdp/Dual_Constraint_Group/Constraint_Matrix.hxx',
            'src/sdpb/pmp2sdp/Dual_Constraint_Group/scale_degree_0_blocks.hxx',
            'src/sdpb/pmp2sdp/Output_SDP/Output_SDP.hxx',
            'src/sdpb/pmp2sdp/Pmp2sdp_Parameters.hxx',
            'src/sdpb/pmp2sdp/pmp2sdp.hxx',
            'src/sdpb/pmp2sdp/write_sdp.hxx',
            'src/sdpb/pmp_read/PMP_Source.hxx',
            'src/sdpb/pmp_read/pmp_read.hxx',
            'src/sdpb/sdp_solve/SDP_Solver_Terminate_Reason.hxx',
            'src/sdpb/sdp_solve/SDP_Source.hxx',
            'src/sdpb/sdp_solve/Search_Direction_Precision.hxx',
            'src/sdpb/sdp_solve/Solver_Parameters.hxx',
            'src/sdpb/sdp_solve/Solver_Parameters/Memory_Limit.hxx',
            'src/sdpb/sdp_solve/Write_Solution.hxx',
            'src/sdpb/sdpb_util/BigFloat.hxx',
            'src/sdpb/sdpb_util/Boost_Float.hxx',
            'src/sdpb/sdpb_util/BuildString.hxx',
            'src/sdpb/sdpb_util/Damped_Rational.hxx',
            'src/sdpb/sdpb_util/Encoding_Points_Rule.hxx',
            'src/sdpb/sdpb_util/Environment.hxx',
            'src/sdpb/sdpb_util/Simple_Matrix.hxx',
            'src/sdpb/sdpb_util/Timers/Timer.hxx',
            'src/sdpb/sdpb_util/Timers/Timers.hxx',
            'src/sdpb/sdpb_util/Verbosity.hxx',
            'src/sdpb/sdpb_util/assert.hxx',
            'src/sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx',
            'src/sdpb/sdpb_util/mpi.hxx',
            'src/sdpb/sdpb_util/mpi_count.hxx',
            'src/sdpb/sdpb_util/ostream/ostream_vector.hxx',
            'src/sdpb/solve/SDPB_App_Parameters.hxx',
            'src/sdpb/solve/SDPB_Parameters.hxx',
            'src/sdpb/solve/Loaded_SDP.hxx',
            'src/sdpb/solve/Solution.hxx',
            'src/sdpb/solve/run_program.hxx',
            'src/sdpb/solve/solve.hxx']
        bld.install_files('${INCLUDEDIR}', installed_headers, cwd=bld.path.find_dir('src'), relative_trick=True)
        bld(rule=write_pkg_config, target='sdpb.pc', vars=['PREFIX', 'LIBDIR', 'INCLUDEDIR', 'git_version', 'DEST_OS'] +
            ['%s_%s' % (var, package) for package in external_packages for var in PKG_CONFIG_VARS],
            install_path='${LIBDIR}/pkgconfig')

    bld.program(source=['apps/pmp2sdp/main.cxx',
                        'apps/pmp2sdp/Pmp2sdp_App_Parameters/Pmp2sdp_App_Parameters.cxx'
                        ],
                target='pmp2sdp',
                cxxflags=default_flags,
                defines=default_defines,
                includes=program_includes,
                use=use_packages
                )

    bld.program(source=['apps/approx_objective/main.cxx',
                        'apps/approx_objective/Approx_Parameters.cxx',
                        'apps/approx_objective/check_solution.cxx',
                        'apps/approx_objective/setup_solver.cxx',
                        'apps/approx_objective/Approx_Objective/Approx_Objective.cxx'],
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
                use=use_packages + ['elemental', 'mpsolve']
                )

    bld.program(source=['external/catch2/catch_amalgamated.cpp',
                        'test/src/integration_tests/main.cxx',
                        'test/src/integration_tests/util/Float.cxx',
                        'test/src/integration_tests/util/diff_functions_json.cxx',
                        'test/src/integration_tests/util/diff_sdp.cxx',
                        'test/src/integration_tests/util/diff_sdpb_out.cxx',
                        'test/src/integration_tests/util/diff_spectrum.cxx',
                        'test/src/integration_tests/util/Parse_SDP.cxx',
                        'test/src/integration_tests/util/process.cxx',
                        'test/src/integration_tests/util/Test_Case_Runner.cxx',
                        'test/src/integration_tests/cases/approx_objective.test.cxx',
                        'test/src/integration_tests/cases/end-to-end.test.cxx',
                        'test/src/integration_tests/cases/pmp2functions.test.cxx',
                        'test/src/integration_tests/cases/pmp2sdp.test.cxx',
                        'test/src/integration_tests/cases/pmp2sdp_options.test.cxx',
                        'test/src/integration_tests/cases/SDPLIB.test.cxx',
                        'test/src/integration_tests/cases/sdpb.test.cxx'],
                target='integration_tests',
                install_path=None,
                cxxflags=default_flags,
                defines=default_defines + ['CATCH_AMALGAMATED_CUSTOM_MAIN'],
                use=use_packages + ['elemental'],
                # Boost.DLL needs libdl for glibc < 2.34
                lib=['dl'],
                includes=program_includes + ['test/src']
                )
    bld.program(source=['external/catch2/catch_amalgamated.cpp',
                        'test/src/unit_tests/main.cxx',
                        'test/src/unit_tests/cases/BigFloat.test.cxx',
                        'test/src/unit_tests/cases/Boost_Float.test.cxx',
                        'test/src/unit_tests/cases/Cgroup_Memory.test.cxx',
                        'test/src/unit_tests/cases/Cholesky_Factor.test.cxx',
                        'test/src/unit_tests/cases/Environment.test.cxx',
                        'test/src/unit_tests/cases/interpolation_primes.test.cxx',
                        'test/src/unit_tests/cases/Line_Input.test.cxx',
                        'test/src/unit_tests/cases/Matrix.test.cxx',
                        'test/src/unit_tests/cases/Memory_Pool.test.cxx',
                        'test/src/unit_tests/cases/Memory_Tracker.test.cxx',
                        'test/src/unit_tests/cases/PMP_Source.test.cxx',
                        'test/src/unit_tests/cases/read_cbor.test.cxx',
                        'test/src/unit_tests/cases/Q_Cholesky.test.cxx',
                        'test/src/unit_tests/cases/SDPA.test.cxx',
                        'test/src/unit_tests/cases/Solver_Parameters.test.cxx',
                        'test/src/unit_tests/cases/Solver_Runtime.test.cxx',
                        'test/src/unit_tests/cases/Staircase_Matrix.test.cxx',
                        'test/src/unit_tests/cases/centrality_correction.test.cxx',
                        'test/src/unit_tests/cases/Timers.test.cxx',
                        'test/src/unit_tests/cases/block_data_serialization.test.cxx',
                        'test/src/unit_tests/cases/block_mapping.test.cxx',
                        'test/src/unit_tests/cases/boost_serialization.test.cxx',
                        'test/src/unit_tests/cases/constraint_residues.test.cxx',
                        'test/src/unit_tests/cases/refine_point.test.cxx',
                        'test/src/unit_tests/cases/refine_point_sdpa.test.cxx',
                        'test/src/unit_tests/cases/combine_rows.test.cxx',
                        'test/src/unit_tests/cases/optimality.test.cxx',
                        'test/src/unit_tests/cases/problem_record.test.cxx',
                        'test/src/unit_tests/cases/direction_error.test.cxx',
                        'test/src/unit_tests/cases/encoding_points.test.cxx',
                        'test/src/unit_tests/cases/working_basis.test.cxx',
                        'test/src/unit_tests/cases/gather_bytes.test.cxx',
                        'test/src/unit_tests/cases/iterations_json.test.cxx',
                        'test/src/unit_tests/cases/json.test.cxx',
                        'test/src/unit_tests/cases/launch.test.cxx',
                        'test/src/unit_tests/cases/multimodular.test.cxx',
                        'test/src/unit_tests/cases/output_paths.test.cxx',
                        'test/src/unit_tests/cases/pmp_sampling.test.cxx',
                        'test/src/unit_tests/cases/read_xml.test.cxx',
                        'test/src/unit_tests/cases/sampling_teams.test.cxx',
                        'test/src/unit_tests/cases/share_processors.test.cxx',
                        'test/src/unit_tests/cases/solve.test.cxx',
                        'test/src/unit_tests/cases/step_with_enough_bits.test.cxx',
                        'test/src/unit_tests/cases/z_normalization.test.cxx'],
                target='unit_tests',
                install_path=None,
                cxxflags=default_flags,
                defines=default_defines + ['CATCH_AMALGAMATED_CUSTOM_MAIN'],
                # The first stack trace library counts. See test/CMakeLists.txt
                use=['boost_stacktrace_basic'] + use_packages + ['elemental'],
                includes=program_includes + ['test/src']
                )
