// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// How the plugin presents itself to VMD, and the library loader the other tests rely on.

#include "DynamicLibrary.h"
#include "GSDPlugin.h"
#include "catch.hpp"
#include "molfile_plugin.h"

#include <string>

TEST_CASE("The plugin registers as the HOOMD-blue GSD reader", "[registration]")
    {
    GSDPlugin p;
    molfile_plugin_t* plugin = p();
    REQUIRE(plugin);

    CHECK(plugin->abiversion == vmdplugin_ABIVERSION);
    CHECK(plugin->type == std::string(MOLFILE_PLUGIN_TYPE));
    CHECK(std::string(plugin->name) == "gsd");
    CHECK(std::string(plugin->prettyname) == "HOOMD-blue GSD File");
    CHECK(std::string(plugin->author) == "Michael P. Howard");
    CHECK(plugin->majorv == 0);
    CHECK(plugin->minorv == 6);
    CHECK(plugin->is_reentrant == VMDPLUGIN_THREADSAFE);
    CHECK(std::string(plugin->filename_extension) == "gsd");

    CHECK(plugin->open_file_read);
    CHECK(plugin->read_structure);
    CHECK(plugin->read_bonds);
    CHECK(plugin->read_next_timestep);
    CHECK(plugin->read_timestep_metadata);
    CHECK(plugin->close_file_read);
    }

TEST_CASE("The library loader finds the plugin's entry points", "[registration]")
    {
    // valid plugin
    SECTION("gsdplugin")
        {
        DynamicLibrary lib("gsdplugin.so");

        // open the plugin library
        REQUIRE(lib.open());

        // initialize the plugin library
        void* ifunc = lib.load("vmdplugin_init");
        REQUIRE(ifunc);

        void* rfunc = lib.load("vmdplugin_register");
        REQUIRE(rfunc);

        void* ffunc = lib.load("vmdplugin_fini");
        REQUIRE(ffunc);

        lib.close();
        }

    // invalid plugin
    SECTION("foobar")
        {
        DynamicLibrary lib("foobar.so");

        // open the plugin library
        REQUIRE(!lib.open());

        // initialize the plugin library
        void* ifunc = lib.load("vmdplugin_init");
        REQUIRE(!ifunc);

        void* rfunc = lib.load("vmdplugin_register");
        REQUIRE(!rfunc);

        void* ffunc = lib.load("vmdplugin_fini");
        REQUIRE(!ffunc);

        lib.close();
        }
    }
