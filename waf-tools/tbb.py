#! /usr/bin/env python
# encoding: utf-8

from check_config import check_config


def configure(conf):
    # Find oneTBB (2021 or later)
    import os

    if not conf.options.tbb_incdir:
        for d in ['TBB_INCLUDE', 'TBB_INCLUDE_DIR', 'TBB_INC_DIR']:
            env_dir = os.getenv(d)
            if env_dir:
                conf.to_log('Setting tbb_incdir using environment variable: ' + d + '=' + env_dir)
                conf.options.tbb_incdir = env_dir

    if not conf.options.tbb_libdir:
        for d in ['TBB_LIB', 'TBB_LIB_DIR']:
            env_dir = os.getenv(d)
            if env_dir:
                conf.to_log('Setting tbb_libdir using environment variable: ' + d + '=' + env_dir)
                conf.options.tbb_libdir = env_dir

    if conf.options.tbb_dir:
        if not conf.options.tbb_incdir:
            conf.options.tbb_incdir = conf.options.tbb_dir + "/include"
        if not conf.options.tbb_libdir:
            conf.options.tbb_libdir = conf.options.tbb_dir + "/lib"
            conf.options.tbb_libdir += " " + conf.options.tbb_dir + "/lib64"

    if conf.options.tbb_incdir:
        tbb_incdir = conf.options.tbb_incdir.split()
    else:
        tbb_incdir = []
    if conf.options.tbb_libdir:
        tbb_libdir = conf.options.tbb_libdir.split()
    else:
        tbb_libdir = []

    if conf.options.tbb_libs:
        tbb_libs = conf.options.tbb_libs.split()
    else:
        tbb_libs = ['tbb']

    check_config(conf,
                 fragment='''
#include <oneapi/tbb/parallel_for.h>
#include <atomic>

int main()
{
    std::atomic<int> sum(0);
    tbb::parallel_for(0, 3, [&](const int i) { sum += i; });
    return sum == 3 ? 0 : 1;
}''',
                 includes=tbb_incdir,
                 uselib_store='tbb',
                 libpath=tbb_libdir,
                 lib=tbb_libs,
                 use=['cxx17'])


def options(opt):
    tbb = opt.add_option_group('oneTBB Options')
    tbb.add_option('--tbb-dir',
                     help='Base directory where tbb is installed')
    tbb.add_option('--tbb-incdir',
                     help='Directory where tbb include files are installed')
    tbb.add_option('--tbb-libdir',
                     help='Directory where tbb library files are installed')
    tbb.add_option('--tbb-libs',
                     help='Names of the tbb libraries without prefix or suffix\n'
                          '(e.g. "tbb")')
