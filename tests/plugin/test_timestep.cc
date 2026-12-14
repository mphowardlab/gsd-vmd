// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// read_next_timestep and read_timestep_metadata: box, positions, velocities and step.

#include "ConsoleCapture.h"
#include "GSDPlugin.h"
#include "GsdWriter.h"
#include "OpenFile.h"
#include "catch.hpp"
#include "molfile_plugin.h"
#include "paths.h"

#include <cmath>
#include <string>
#include <vector>

namespace
    {
//! Write one frame of two particles in a box with edge lengths and tilt factors \a box
std::string one_frame_in(const std::string& name, const float* box)
    {
    const uint32_t N = 2;
    const float position[6] = {1, 2, 3, 4, 5, 6};
    GsdWriter w(name);
    w.chunk("configuration/box", 6, 1, box);
    w.chunk("particles/N", 1, 1, &N);
    w.chunk("particles/position", 2, 3, position);
    w.end_frame();
    return w.close();
    }

//! Write two frames of a system that starts at rest: only frame 1 has velocities
/*!
 * gsd.hoomd leaves out chunks that hold the schema's default, so velocities of zero are not
 * written to frame 0.
 */
std::string starts_at_rest(const std::string& name)
    {
    const float position1[6] = {1.5f, 2.5f, 3.5f, 4.5f, 5.5f, 6.5f};
    const float velocity1[6] = {-1, -2, -3, -4, -5, -6};
    GsdWriter w(name);
    write_two_particles(w);
    w.end_frame();
    w.chunk("particles/position", 2, 3, position1);
    w.chunk("particles/velocity", 2, 3, velocity1);
    w.end_frame();
    return w.close();
    }
    } // namespace

TEST_CASE("A HOOMD-written file has the expected frame", "[timestep][valid]")
    {
    GSDPlugin p;
    molfile_plugin_t* plugin = p();
    REQUIRE(plugin);

    int natoms = 0;
    void* v = plugin->open_file_read(data_path("test.gsd").c_str(), "gsd", &natoms);
    REQUIRE(v != NULL);
    REQUIRE(natoms == 2);

    SECTION("metadata")
        {
        molfile_timestep_metadata_t* meta = new molfile_timestep_metadata_t;

        // no more REQUIRE until meta is freed
        int retval = plugin->read_timestep_metadata(v, meta);
        CHECK(retval == MOLFILE_SUCCESS);
        CHECK(meta->count == 1);
        CHECK(meta->has_velocities);

        delete meta;
        }

    SECTION("timestep")
        {
        molfile_timestep_t* ts = new molfile_timestep_t;
        ts->coords = new float[natoms * 3];
        ts->velocities = new float[natoms * 3];

        // no more REQUIRE until memory is freed
        int retval = plugin->read_next_timestep(v, natoms, ts);
        CHECK(retval == MOLFILE_SUCCESS);

        // check timestep
        CHECK(ts->physical_time == Approx(0.));

        // check simulation box
        CHECK(ts->A == Approx(20.0));
        CHECK(ts->B == Approx(20.0));
        CHECK(ts->C == Approx(20.0));
        CHECK(ts->alpha == Approx(90.0));
        CHECK(ts->beta == Approx(90.0));
        CHECK(ts->gamma == Approx(90.0));

        // check positions
        // particle 1: x, y, z
        CHECK(ts->coords[0] == Approx(1.));
        CHECK(ts->coords[1] == Approx(2.));
        CHECK(ts->coords[2] == Approx(3.));
        // particle 2: x, y, z
        CHECK(ts->coords[3] == Approx(4.));
        CHECK(ts->coords[4] == Approx(5.));
        CHECK(ts->coords[5] == Approx(6.));

        // check velocities
        // particle 1: x, y, z
        CHECK(ts->velocities[0] == Approx(-1.));
        CHECK(ts->velocities[1] == Approx(-2.));
        CHECK(ts->velocities[2] == Approx(-3.));
        // particle 2: x, y, z
        CHECK(ts->velocities[3] == Approx(-4.));
        CHECK(ts->velocities[4] == Approx(-5.));
        CHECK(ts->velocities[5] == Approx(-6.));

        // passing a null pointer should return success, but we've also reached EOF
        // so it should just return as such
        retval = plugin->read_next_timestep(v, natoms, NULL);
        CHECK(retval == MOLFILE_EOF);

        delete[] ts->coords;
        delete[] ts->velocities;
        delete ts;
        }

    plugin->close_file_read(v);
    }

TEST_CASE("Triclinic box is converted to lattice lengths and angles", "[timestep][valid]")
    {
    const float box[6] = {10, 8, 6, 0.5f, 0.2f, 0.3f};
    GSDPlugin p;
    OpenFile f(p(), one_frame_in("timestep_triclinic", box));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    // expected values computed from the box vectors (10,0,0), (4,8,0), (1.2,1.8,6)
    molfile_timestep_t ts;
    REQUIRE(f.read_frame(ts) == MOLFILE_SUCCESS);
    CHECK(ts.A == Approx(10.0));
    CHECK(ts.B == Approx(8.94427191));
    CHECK(ts.C == Approx(6.37808749));
    CHECK(ts.alpha == Approx(70.3324174));
    CHECK(ts.beta == Approx(79.1554999));
    CHECK(ts.gamma == Approx(63.4349488));
    }

TEST_CASE("Nearly parallel box vectors give an angle of zero rather than NaN", "[timestep][valid]")
    {
    // tilt factors so large that rounding puts cos(alpha) just above 1
    const float box[6] = {10, 10, 10, -67170112.0f, -92302384.0f, 0.5302836298942566f};
    GSDPlugin p;
    OpenFile f(p(), one_frame_in("timestep_extreme_tilt", box));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_t ts;
    REQUIRE(f.read_frame(ts) == MOLFILE_SUCCESS);
    CHECK(std::isfinite(ts.alpha));
    CHECK(std::isfinite(ts.beta));
    CHECK(std::isfinite(ts.gamma));
    CHECK(ts.alpha < 0.01f);
    }

TEST_CASE("Frames in 64-bit floating point are read", "[timestep][valid]")
    {
    // HOOMD schema 2: frame 1 has its own step, box and positions, but no velocities
    const double box0[6] = {10, 10, 10, 0, 0, 0};
    const double box1[6] = {12, 12, 12, 0, 0, 0};
    const double position0[6] = {1, 2, 3, 4, 5, 6};
    const double position1[6] = {1.5, 2.5, 3.5, 4.5, 5.5, 6.5};
    const double velocity[6] = {-1, -2, -3, -4, -5, -6};
    const uint32_t N = 2;
    const uint64_t step0 = 0, step1 = 100;
    GsdWriter w("timestep_double", "hoomd", 2);
    w.chunk("configuration/step", 1, 1, &step0);
    w.chunk("configuration/box", 6, 1, box0);
    w.chunk("particles/N", 1, 1, &N);
    w.chunk("particles/position", 2, 3, position0);
    w.chunk("particles/velocity", 2, 3, velocity);
    w.end_frame();
    w.chunk("configuration/step", 1, 1, &step1);
    w.chunk("configuration/box", 6, 1, box1);
    w.chunk("particles/position", 2, 3, position1);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, true) == MOLFILE_SUCCESS);
    CHECK(ts.A == Approx(10.0));
    CHECK(coords[0] == Approx(1.0));
    CHECK(coords[5] == Approx(6.0));
    CHECK(velocities[0] == Approx(-1.0));
    CHECK(velocities[5] == Approx(-6.0));

    // frame 1 has no velocities of its own, so frame 0's are used
    REQUIRE(f.read_frame(ts, coords, velocities, true) == MOLFILE_SUCCESS);
    CHECK(ts.physical_time == Approx(100.0));
    CHECK(ts.A == Approx(12.0));
    CHECK(coords[0] == Approx(1.5));
    CHECK(coords[5] == Approx(6.5));
    CHECK(velocities[0] == Approx(-1.0));
    CHECK(velocities[5] == Approx(-6.0));
    }

TEST_CASE("A box stored only in frame 0 applies to later frames", "[timestep][regression]")
    {
    // gsd.hoomd writes a box that does not change only in frame 0; v0.6.0 refused frame 1
    const float position1[6] = {1.5f, 2.5f, 3.5f, 4.5f, 5.5f, 6.5f};
    const uint64_t step0 = 0, step1 = 100;
    GsdWriter w("timestep_static_box");
    w.chunk("configuration/step", 1, 1, &step0);
    write_two_particles(w);
    w.end_frame();
    w.chunk("configuration/step", 1, 1, &step1);
    w.chunk("particles/position", 2, 3, position1);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, false) == MOLFILE_SUCCESS);

    REQUIRE(f.read_frame(ts, coords, velocities, false) == MOLFILE_SUCCESS);
    CHECK(ts.physical_time == Approx(100.0));
    CHECK(ts.A == Approx(10.0));
    CHECK(ts.B == Approx(10.0));
    CHECK(ts.C == Approx(10.0));
    CHECK(ts.gamma == Approx(90.0));
    CHECK(coords[0] == Approx(1.5));
    CHECK(coords[5] == Approx(6.5));
    }

TEST_CASE("A file without a box has the schema's default box", "[timestep][valid]")
    {
    // the HOOMD schema's default box is a cube of edge 1
    const uint32_t N = 2;
    const float position[6] = {1, 2, 3, 4, 5, 6};
    GsdWriter w("timestep_no_box");
    w.chunk("particles/N", 1, 1, &N);
    w.chunk("particles/position", 2, 3, position);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, false) == MOLFILE_SUCCESS);
    CHECK(ts.A == Approx(1.0));
    CHECK(ts.B == Approx(1.0));
    CHECK(ts.C == Approx(1.0));
    CHECK(ts.alpha == Approx(90.0));
    CHECK(ts.beta == Approx(90.0));
    CHECK(ts.gamma == Approx(90.0));
    }

TEST_CASE("A frame without a step has the step of frame 0", "[timestep][valid]")
    {
    // gsd.hoomd leaves out a step equal to frame 0's
    const uint64_t step0 = 500;
    const float position1[6] = {1.5f, 2.5f, 3.5f, 4.5f, 5.5f, 6.5f};
    GsdWriter w("timestep_static_step");
    w.chunk("configuration/step", 1, 1, &step0);
    write_two_particles(w);
    w.end_frame();
    w.chunk("particles/position", 2, 3, position1);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    REQUIRE(p()->read_next_timestep(f.handle(), f.natoms(), NULL) == MOLFILE_SUCCESS);
    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, false) == MOLFILE_SUCCESS);
    CHECK(ts.physical_time == Approx(500.0));
    CHECK(coords[0] == Approx(1.5));
    }

TEST_CASE("Positions that are not floating point are rejected", "[timestep][malformed]")
    {
    // in frame 1: open_file_read already rejects them in frame 0
    const int32_t position1[6] = {1, 2, 3, 4, 5, 6};
    GsdWriter w("timestep_position_int32");
    write_two_particles(w);
    w.end_frame();
    w.chunk("particles/position", 2, 3, position1);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_t ts;
    REQUIRE(f.read_frame(ts) == MOLFILE_SUCCESS);
    CHECK(f.read_frame(ts) == MOLFILE_ERROR);
    }

TEST_CASE("Frame chunks of the wrong type are rejected", "[timestep][malformed]")
    {
    GSDPlugin p;
    molfile_timestep_t ts;
    std::vector<float> coords, velocities;

    SECTION("box stored as int32")
        {
        const int32_t box[6] = {10, 10, 10, 0, 0, 0};
        const uint32_t N = 2;
        const float position[6] = {1, 2, 3, 4, 5, 6};
        GsdWriter w("timestep_box_int32");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.chunk("particles/position", 2, 3, position);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        CHECK(f.read_frame(ts, coords, velocities, false) == MOLFILE_ERROR);
        }

    SECTION("velocity stored as int32")
        {
        const int32_t velocity[6] = {-1, -2, -3, -4, -5, -6};
        GsdWriter w("timestep_velocity_int32");
        write_two_particles(w);
        w.chunk("particles/velocity", 2, 3, velocity);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        CHECK(f.read_frame(ts, coords, velocities, true) == MOLFILE_ERROR);
        }

    SECTION("step stored as double")
        {
        // 8 bytes, like the uint64 it should be, so only the element type tells them apart
        const double step = 100;
        GsdWriter w("timestep_step_double");
        w.chunk("configuration/step", 1, 1, &step);
        write_two_particles(w);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);
        CHECK(f.read_frame(ts, coords, velocities, false) == MOLFILE_ERROR);
        }
    }

TEST_CASE("A particle count other than frame 0's is refused", "[timestep][malformed]")
    {
    GSDPlugin p;

    SECTION("asked for by the caller")
        {
        // VMD passes the count open_file_read reported; a caller asking for fewer particles would
        // receive more coordinates than it allocated
        GsdWriter w("timestep_other_count");
        write_two_particles(w);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

        std::vector<float> coords(6, 0.0f);
        molfile_timestep_t ts = molfile_timestep_t();
        ts.coords = &coords[0];
        ConsoleCapture console(p());
        CHECK(p()->read_next_timestep(f.handle(), 1, &ts) == MOLFILE_ERROR);
        CHECK_THAT(console.messages(),
                   Catch::Contains("The file has 2 particles, but VMD expects 1"));
        }

    SECTION("stored in a later frame")
        {
        const uint32_t N1 = 3;
        const float position1[9] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        GsdWriter w("timestep_count_changes");
        write_two_particles(w);
        w.end_frame();
        w.chunk("particles/N", 1, 1, &N1);
        w.chunk("particles/position", 3, 3, position1);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

        REQUIRE(p()->read_next_timestep(f.handle(), f.natoms(), NULL) == MOLFILE_SUCCESS);
        molfile_timestep_t ts;
        std::vector<float> coords, velocities;
        ConsoleCapture console(p());
        CHECK(f.read_frame(ts, coords, velocities, false) == MOLFILE_ERROR);
        CHECK_THAT(console.messages(), Catch::Contains("(3 in frame 1, but 2 in frame 0)"));
        }
    }

TEST_CASE("A file without velocities reports none", "[timestep][valid]")
    {
    GsdWriter w("timestep_no_velocity");
    write_two_particles(w);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());

    molfile_timestep_metadata_t meta;
    REQUIRE(f.read_metadata(meta) == MOLFILE_SUCCESS);
    CHECK(meta.count == 1);
    CHECK(meta.has_velocities == 0);
    }

TEST_CASE("Velocities first written after frame 0 are reported", "[timestep][valid]")
    {
    GSDPlugin p;
    OpenFile f(p(), starts_at_rest("timestep_velocity_later"));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_metadata_t meta;
    REQUIRE(f.read_metadata(meta) == MOLFILE_SUCCESS);
    CHECK(meta.has_velocities == 1);

    REQUIRE(p()->read_next_timestep(f.handle(), f.natoms(), NULL) == MOLFILE_SUCCESS);
    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, true) == MOLFILE_SUCCESS);
    CHECK(velocities[0] == Approx(-1.0));
    CHECK(velocities[5] == Approx(-6.0));
    }

TEST_CASE("Velocities missing from a frame and from frame 0 read as zero", "[timestep][valid]")
    {
    // zero is the schema's default velocity
    GSDPlugin p;
    OpenFile f(p(), starts_at_rest("timestep_velocity_default"));
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, true) == MOLFILE_SUCCESS);
    for (size_t i = 0; i < velocities.size(); ++i)
        CHECK(velocities[i] == 0.0f);
    CHECK(coords[0] == Approx(1.0));
    }

TEST_CASE("A frame without positions uses those of frame 0", "[timestep][valid]")
    {
    // gsd.hoomd leaves out positions that equal frame 0's; v0.6.0 stopped reading at that frame
    const uint64_t step1 = 100;
    GsdWriter w("timestep_static_positions");
    write_two_particles(w);
    w.end_frame();
    w.chunk("configuration/step", 1, 1, &step1);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    REQUIRE(p()->read_next_timestep(f.handle(), f.natoms(), NULL) == MOLFILE_SUCCESS);
    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, false) == MOLFILE_SUCCESS);
    CHECK(ts.physical_time == Approx(100.0));
    for (size_t i = 0; i < coords.size(); ++i)
        CHECK(coords[i] == Approx(float(i + 1)));
    }
