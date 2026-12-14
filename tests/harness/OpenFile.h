// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#ifndef GSDVMD_TESTS_OPEN_FILE_H_
#define GSDVMD_TESTS_OPEN_FILE_H_

#include "molfile_plugin.h"

#include <limits>
#include <string>
#include <vector>

//! A file opened through the plugin, closed when it goes out of scope
/*!
 * The methods call the plugin in the order VMD does: open, structure, bonds, then frames.
 */
class OpenFile
    {
    public:
    OpenFile(molfile_plugin_t* plugin, const std::string& fname)
        : plugin_(plugin), natoms_(0), handle_(NULL)
        {
        handle_ = plugin_->open_file_read(fname.c_str(), "gsd", &natoms_);
        }

    ~OpenFile()
        {
        if (handle_)
            plugin_->close_file_read(handle_);
        }

    bool is_open() const
        {
        return handle_ != NULL;
        }

    int natoms() const
        {
        return natoms_;
        }

    //! The plugin's handle, for calls that break VMD's usual pattern
    void* handle() const
        {
        return handle_;
        }

    //! Read the structure into \a atoms
    int read_structure(std::vector<molfile_atom_t>& atoms)
        {
        atoms.assign(natoms_, molfile_atom_t());
        int optflags = 0;
        return plugin_->read_structure(handle_, &optflags, &atoms[0]);
        }

    int read_structure()
        {
        std::vector<molfile_atom_t> atoms;
        return read_structure(atoms);
        }

    //! Read the bonds into \a from and \a to (1-indexed), the type of each into \a types (empty if
    //! the plugin gives none), and the bond type names into \a names
    int read_bonds(std::vector<int>& from,
                   std::vector<int>& to,
                   std::vector<int>& types,
                   std::vector<std::string>& names)
        {
        int nbonds = 0, nbondtypes = 0;
        int *pfrom = NULL, *pto = NULL, *bondtype = NULL;
        float* bondorder = NULL;
        char** bondtypename = NULL;
        int retval = plugin_->read_bonds(handle_,
                                         &nbonds,
                                         &pfrom,
                                         &pto,
                                         &bondorder,
                                         &bondtype,
                                         &nbondtypes,
                                         &bondtypename);
        from.assign(pfrom, pfrom + nbonds);
        to.assign(pto, pto + nbonds);
        if (bondtype)
            types.assign(bondtype, bondtype + nbonds);
        else
            types.clear();
        names.assign(bondtypename, bondtypename + nbondtypes);
        return retval;
        }

    int read_bonds(std::vector<int>& from, std::vector<int>& to, std::vector<std::string>& names)
        {
        std::vector<int> types;
        return read_bonds(from, to, types, names);
        }

    int read_bonds()
        {
        std::vector<int> from, to;
        std::vector<std::string> names;
        return read_bonds(from, to, names);
        }

    //! Read the trajectory metadata into \a meta
    int read_metadata(molfile_timestep_metadata_t& meta)
        {
        meta = molfile_timestep_metadata_t();
        return plugin_->read_timestep_metadata(handle_, &meta);
        }

    //! Read the next frame into \a ts, \a coords, and (if requested) \a velocities
    /*!
     * Both arrays start as NaN, so every value a test checks is one the plugin wrote.
     */
    int read_frame(molfile_timestep_t& ts,
                   std::vector<float>& coords,
                   std::vector<float>& velocities,
                   bool with_velocities)
        {
        coords.assign(3 * natoms_, std::numeric_limits<float>::quiet_NaN());
        velocities.assign(3 * natoms_, std::numeric_limits<float>::quiet_NaN());
        ts = molfile_timestep_t();
        ts.coords = &coords[0];
        ts.velocities = with_velocities ? &velocities[0] : NULL;
        return plugin_->read_next_timestep(handle_, natoms_, &ts);
        }

    int read_frame(molfile_timestep_t& ts)
        {
        std::vector<float> coords, velocities;
        return read_frame(ts, coords, velocities, false);
        }

    private:
    molfile_plugin_t* plugin_;
    int natoms_;
    void* handle_;

    // not copyable: the handle is closed in the destructor
    OpenFile(const OpenFile&);
    OpenFile& operator=(const OpenFile&);
    };

#endif // GSDVMD_TESTS_OPEN_FILE_H_
