// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// read_bonds: the bond count, the bond list, and the bond types and their names.

#include "ConsoleCapture.h"
#include "GSDPlugin.h"
#include "GsdWriter.h"
#include "OpenFile.h"
#include "catch.hpp"
#include "molfile_plugin.h"
#include "paths.h"

#include <string>
#include <vector>

namespace
    {
//! Write a file of two particles joined by one bond between \a group[0] and \a group[1]
std::string one_bond(const std::string& name, const uint32_t* group)
    {
    const uint32_t nbonds = 1;
    GsdWriter w(name);
    write_two_particles(w);
    w.chunk("bonds/N", 1, 1, &nbonds);
    w.chunk("bonds/group", 1, 2, group);
    w.end_frame();
    return w.close();
    }

//! Write three particles joined by bonds 0-1 and 1-2, with the bond type names "AB" and "BB"
/*!
 * \a type_ids gives each bond's type, or is NULL to leave bonds/typeid out.
 */
std::string two_typed_bonds(const std::string& name, const uint32_t* type_ids)
    {
    const float box[6] = {10, 10, 10, 0, 0, 0};
    const uint32_t N = 3, nbonds = 2;
    const float position[9] = {0, 0, 0, 1, 0, 0, 2, 0, 0};
    const uint8_t bond_types[2 * 3] = {'A', 'B', 0, 'B', 'B', 0};
    const uint32_t group[4] = {0, 1, 1, 2};
    GsdWriter w(name);
    w.chunk("configuration/box", 6, 1, box);
    w.chunk("particles/N", 1, 1, &N);
    w.chunk("particles/position", 3, 3, position);
    w.chunk("bonds/N", 1, 1, &nbonds);
    w.chunk("bonds/types", 2, 3, bond_types);
    if (type_ids)
        w.chunk("bonds/typeid", 2, 1, type_ids);
    w.chunk("bonds/group", 2, 2, group);
    w.end_frame();
    return w.close();
    }
    } // namespace

TEST_CASE("A HOOMD-written file has the expected bond", "[bonds][valid]")
    {
    GSDPlugin p;
    molfile_plugin_t* plugin = p();
    REQUIRE(plugin);

    int natoms = 0;
    void* v = plugin->open_file_read(data_path("test.gsd").c_str(), "gsd", &natoms);
    REQUIRE(v != NULL);
    REQUIRE(natoms == 2);

    int nbonds, nbondtypes;
    int *from, *to, *bondtype;
    float* bondorder;
    char** bondtypename;
    int retval = plugin->read_bonds(v,
                                    &nbonds,
                                    &from,
                                    &to,
                                    &bondorder,
                                    &bondtype,
                                    &nbondtypes,
                                    &bondtypename);
    REQUIRE(retval == MOLFILE_SUCCESS);

    // bondorder is not supplied
    REQUIRE(bondorder == NULL);

    // bond from 0->1, which is 1-indexed in vmd
    REQUIRE(nbonds == 1);
    CHECK(from[0] == 1);
    CHECK(to[0] == 2);

    // only one bond type
    REQUIRE(nbondtypes == 1);
    CHECK(std::string(bondtypename[0]) == "C");

    plugin->close_file_read(v);
    }

TEST_CASE("Bonds stored as signed integers are accepted", "[bonds][valid]")
    {
    // gsd.hoomd writes bond type names as int8 and the count and members as int32
    const float box[6] = {10, 10, 10, 0, 0, 0};
    const int32_t N = 3, nbonds = 2;
    const float position[9] = {0, 0, 0, 1, 0, 0, 2, 0, 0};
    const int8_t bond_types[2 * 3] = {'A', 'B', 0, 'B', 'B', 0};
    const int32_t group[4] = {0, 1, 1, 2};
    GsdWriter w("bonds_signed_types");
    w.chunk("configuration/box", 6, 1, box);
    w.chunk("particles/N", 1, 1, &N);
    w.chunk("particles/position", 3, 3, position);
    w.chunk("bonds/N", 1, 1, &nbonds);
    w.chunk("bonds/types", 2, 3, bond_types);
    w.chunk("bonds/group", 2, 2, group);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    std::vector<int> from, to;
    std::vector<std::string> names;
    REQUIRE(f.read_bonds(from, to, names) == MOLFILE_SUCCESS);
    REQUIRE(from.size() == 2);
    CHECK(from[0] == 1);
    CHECK(to[0] == 2);
    CHECK(from[1] == 2);
    CHECK(to[1] == 3);
    REQUIRE(names.size() == 2);
    CHECK(names[0] == "AB");
    CHECK(names[1] == "BB");
    }

TEST_CASE("Each bond has the type its type id names", "[bonds][valid]")
    {
    const uint32_t type_ids[2] = {1, 0};
    GSDPlugin p;
    OpenFile f(p(), two_typed_bonds("bonds_typeid", type_ids));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    std::vector<int> from, to, types;
    std::vector<std::string> names;
    REQUIRE(f.read_bonds(from, to, types, names) == MOLFILE_SUCCESS);
    REQUIRE(types.size() == 2);
    CHECK(types[0] == 1);
    CHECK(types[1] == 0);
    REQUIRE(names.size() == 2);
    CHECK(names[1] == "BB");
    }

TEST_CASE("Without type ids every bond has the first type", "[bonds][valid]")
    {
    // the schema's default type id is 0
    GSDPlugin p;
    OpenFile f(p(), two_typed_bonds("bonds_no_typeid", NULL));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    std::vector<int> from, to, types;
    std::vector<std::string> names;
    REQUIRE(f.read_bonds(from, to, types, names) == MOLFILE_SUCCESS);
    REQUIRE(types.size() == 2);
    CHECK(types[0] == 0);
    CHECK(types[1] == 0);
    }

TEST_CASE("Without type names bonds have no type", "[bonds][valid]")
    {
    // the schema's default list of bond types is empty, so a type id names nothing
    const uint32_t group[2] = {0, 1};
    GSDPlugin p;
    OpenFile f(p(), one_bond("bonds_no_types", group));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    std::vector<int> from, to, types;
    std::vector<std::string> names;
    REQUIRE(f.read_bonds(from, to, types, names) == MOLFILE_SUCCESS);
    CHECK(from.size() == 1);
    CHECK(types.empty());
    CHECK(names.empty());
    }

TEST_CASE("The bond type names end with a NULL entry", "[bonds][valid]")
    {
    // molfile_plugin.h asks for a NULL terminated list of names
    GSDPlugin p;
    molfile_plugin_t* plugin = p();
    OpenFile f(plugin, two_typed_bonds("bonds_names_terminated", NULL));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    int nbonds = 0, nbondtypes = 0;
    int *from = NULL, *to = NULL, *bondtype = NULL;
    float* bondorder = NULL;
    char** bondtypename = NULL;
    REQUIRE(plugin->read_bonds(f.handle(),
                               &nbonds,
                               &from,
                               &to,
                               &bondorder,
                               &bondtype,
                               &nbondtypes,
                               &bondtypename)
            == MOLFILE_SUCCESS);
    REQUIRE(nbondtypes == 2);
    CHECK(bondtypename[nbondtypes] == NULL);
    }

TEST_CASE("Bond type ids that name no type are rejected", "[bonds][malformed]")
    {
    GSDPlugin p;

    SECTION("type id past the last type")
        {
        const uint32_t type_ids[2] = {0, 2};
        OpenFile f(p(), two_typed_bonds("bonds_typeid_past_end", type_ids));
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        ConsoleCapture console(p());
        CHECK(f.read_bonds() == MOLFILE_ERROR);
        CHECK_THAT(console.messages(), Catch::Contains("Invalid type ID 2 for bond 1 (max: 1)"));
        }

    SECTION("type ids stored as floats")
        {
        const float box[6] = {10, 10, 10, 0, 0, 0};
        const uint32_t N = 3, nbonds = 2;
        const float position[9] = {0, 0, 0, 1, 0, 0, 2, 0, 0};
        const uint8_t bond_types[2 * 3] = {'A', 'B', 0, 'B', 'B', 0};
        const float type_ids[2] = {0, 1};
        const uint32_t group[4] = {0, 1, 1, 2};
        GsdWriter w("bonds_typeid_float");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.chunk("particles/position", 3, 3, position);
        w.chunk("bonds/N", 1, 1, &nbonds);
        w.chunk("bonds/types", 2, 3, bond_types);
        w.chunk("bonds/typeid", 2, 1, type_ids);
        w.chunk("bonds/group", 2, 2, group);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        CHECK(f.read_bonds() == MOLFILE_ERROR);
        }
    }

TEST_CASE("Bond type names that are not stored as bytes are rejected", "[bonds][malformed]")
    {
    // read as bytes, 8 four-byte integers overflowed the name buffer
    const uint32_t names[8] = {0};
    const uint32_t group[2] = {0, 1};
    const uint32_t nbonds = 1;
    GsdWriter w("bonds_types_uint32");
    write_two_particles(w);
    w.chunk("bonds/N", 1, 1, &nbonds);
    w.chunk("bonds/types", 1, 8, names);
    w.chunk("bonds/group", 1, 2, group);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
    CHECK(f.read_bonds() == MOLFILE_ERROR);
    }

TEST_CASE("A malformed bond count is an error rather than no bonds", "[bonds][malformed]")
    {
    // bonds/N must hold one value; two of them used to be read as "no bonds"
    const uint32_t nbonds[2] = {1, 1};
    const uint32_t group[2] = {0, 1};
    GsdWriter w("bonds_count_shape");
    write_two_particles(w);
    w.chunk("bonds/N", 2, 1, nbonds);
    w.chunk("bonds/group", 1, 2, group);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
    CHECK(f.read_bonds() == MOLFILE_ERROR);
    }

TEST_CASE("Bonds that name particles past the last one are rejected", "[bonds][malformed]")
    {
    GSDPlugin p;

    SECTION("index one past the end")
        {
        const uint32_t group[2] = {0, 2};
        OpenFile f(p(), one_bond("bonds_past_end", group));
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        CHECK(f.read_bonds() == MOLFILE_ERROR);
        }

    SECTION("index that wraps to -1 when converted to int")
        {
        const uint32_t group[2] = {0, 0xFFFFFFFFu};
        OpenFile f(p(), one_bond("bonds_index_wraps", group));
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        CHECK(f.read_bonds() == MOLFILE_ERROR);
        }
    }

TEST_CASE("A bond count without a bond list is an error", "[bonds][malformed]")
    {
    const uint32_t nbonds = 1;
    GsdWriter w("bonds_no_group");
    write_two_particles(w);
    w.chunk("bonds/N", 1, 1, &nbonds);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
    CHECK(f.read_bonds() == MOLFILE_ERROR);
    }

TEST_CASE("A bond list that claims more data than the file holds is rejected", "[bonds][malformed]")
    {
    // the plugin allocated what the chunk claimed before GSD found that the file is too short
    const uint32_t nbonds = 1 << 20;
    const uint32_t group[2] = {0, 1};
    GsdWriter w("bonds_group_past_end");
    write_two_particles(w);
    w.chunk("bonds/group", 1, 2, group);
    w.chunk("bonds/N", 1, 1, &nbonds);
    w.end_frame();
    const std::string path = w.close();
    claim_rows(path, "bonds/group", nbonds);

    GSDPlugin p;
    OpenFile f(p(), path);
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
    ConsoleCapture console(p());
    CHECK(f.read_bonds() == MOLFILE_ERROR);
    CHECK_THAT(console.messages(),
               Catch::Contains("'bonds/group' in frame 0 runs past the end of the file"));
    }
