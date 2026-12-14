// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#include "gsd.h"
#include "molfile_plugin.h"
#include "vmdconio.h"

#include <errno.h>
#include <limits.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#define _USE_MATH_DEFINES
#include <math.h>

//! Format for file names in messages
/*!
 * vmdcon_printf formats into a buffer of MOLFILE_BIGBUFSIZ bytes without checking the length, so
 * file names, the only text in our messages that does not come from the plugin, are truncated.
 */
#define FILENAME_FORMAT "%.1024s"

//! Safely multiply a 2d array size accounting for overflow.
/*!
 * \param N First array dimension
 * \param M Second array dimension
 * \param element_size Number of bytes per element
 * \param total_size Total number of bytes for array (output)
 * \returns 0 on success, -1 on error
 */
static int safe_multiply_size(size_t N, size_t M, size_t element_size, size_t* total_size)
    {
    if (N == 0 || M == 0 || element_size == 0)
        {
        *total_size = 0;
        return 0;
        }

    if (N > SIZE_MAX / M)
        return -1;
    size_t num_elements = N * M;

    if (num_elements > SIZE_MAX / element_size)
        return -1;

    *total_size = num_elements * element_size;
    return 0;
    }

//! Safely allocate a chunk of 2D memory without allowing overflow
/*!
 * \param N First array dimension
 * \param M Second array dimension
 * \param element_size Number of bytes per element
 * \returns Allocated pointer on success or NULL on error
 */
static void* safe_malloc(size_t N, size_t M, size_t element_size)
    {
    size_t num_bytes = 0;
    if (safe_multiply_size(N, M, element_size, &num_bytes) == 0 && num_bytes > 0)
        {
        return malloc(num_bytes);
        }
    else
        {
        return NULL;
        }
    }

//! Macro to safely free and NULL a pointer \a p
#define SAFE_FREE(p)  \
    do                \
        {             \
        if (p)        \
            {         \
            free(p);  \
            p = NULL; \
            }         \
        } while (0)

//! Resize memory
/*!
 * \param buffer Pointer to temporary memory (output)
 * \param buffer_capacity Number of bytes the \a buffer can hold (output)
 * \param N First array dimension
 * \param M Second array dimension
 * \param element_size Number of bytes per element
 * \returns 0 on success, -1 on error
 */
static int resize(void** buffer, size_t* buffer_capacity, size_t N, size_t M, size_t element_size)
    {
    size_t num_bytes = 0;
    if (safe_multiply_size(N, M, element_size, &num_bytes) != 0)
        return -1;

    // no need to resize, buffer always grows
    if (num_bytes <= *buffer_capacity)
        return 0;

    // reallocate the buffer
    SAFE_FREE(*buffer);
    *buffer = malloc(num_bytes);
    if (!*buffer)
        {
        *buffer_capacity = 0;
        return -1;
        }
    else
        {
        *buffer_capacity = num_bytes;
        return 0;
        }
    }

//! GSD handle object
typedef struct gsd_handle gsd_handle_t;

//! String type map
/*!
 * Maps an index to a string name
 */
typedef struct
    {
    int ntypes;  //!< Number of types mapped
    char** type; //!< Names of types
    } typemap_t;

//! Reallocate a type map and null entry strings
/*!
 * \param typemap String type map to reallocate
 * \param ntypes Number of types to allocate for
 * \returns 0 on success, -1 on failure
 *
 * When \a ntypes is 0 or the call fails, all memory is freed and pointers are nulled. When \a
 * ntypes is greater than 0, memory for the map is allocated and each entry initialized to a NULL
 * pointer when the call is successful. One more entry, always NULL, ends the list, because VMD
 * asks for bond type names as a NULL terminated list.
 *
 * \warning Any values stored in the map are lost on reallocation.
 */
static int reallocate_typemap(typemap_t* typemap, int ntypes)
    {
    if (!typemap)
        return -1;

    // free any existing memory
    if (typemap->type)
        {
        for (int i = 0; i < typemap->ntypes; ++i)
            {
            SAFE_FREE(typemap->type[i]);
            }
        SAFE_FREE(typemap->type);
        }

    // try to allocate the memory for the requested number of types
    typemap->ntypes = ntypes;
    if (ntypes > 0)
        {
        typemap->type = (char**)safe_malloc((size_t)ntypes + 1, 1, sizeof(char*));
        // quit early on failed allocation
        if (!typemap->type)
            {
            typemap->ntypes = 0;
            return -1;
            }

        // otherwise null every type pointer, and the one that ends the list
        for (int i = 0; i <= typemap->ntypes; ++i)
            {
            typemap->type[i] = NULL;
            }
        }

    return 0;
    }

//! Type map constructor
/*!
 * \param ntypes Number of types to hold in the map
 * \returns An initialized type map with all entries set to NULL pointers
 */
static typemap_t* allocate_typemap(int ntypes)
    {
    typemap_t* typemap = (typemap_t*)malloc(sizeof(typemap_t));
    if (!typemap)
        return NULL;

    // default initialize, then immediately reallocate to right size
    typemap->ntypes = 0;
    typemap->type = NULL;
    const int retval = reallocate_typemap(typemap, ntypes);
    if (retval != 0)
        {
        SAFE_FREE(typemap);
        }

    return typemap;
    }

//! Type map destructor
/*!
 * \param typemap String type map to free
 *
 * \post All memory is freed, and \a typemap is set to NULL.
 *
 * This function is safe to call even if \a typemap is not allocated.
 */
static void free_typemap(typemap_t* typemap)
    {
    if (!typemap)
        return;

    // free any existing memory by calling a reallocation
    reallocate_typemap(typemap, 0);
    SAFE_FREE(typemap);
    }

//! GSD trajectory
typedef struct
    {
    gsd_handle_t* handle; //!< GSD file handle
    bool is_open;         //!< True once \a handle has been opened successfully
    int frame;            //!< Current frame index
    int numframes;        //!< Number of frames in gsd file
    int natoms;           //!< Number of atoms in first frame
    typemap_t* typemap;   //!< Type map

    int nbonds;         //!< Number of bonds
    int* bond_from;     //!< First particle in bond (1-indexed)
    int* bond_to;       //!< Second particle in bond (1-indexed)
    int* bond_type;     //!< Type of each bond, or NULL if the file names no bond types
    typemap_t* bondmap; //!< Bond map
    } gsd_trajectory_t;

//! Constructor for GSD trajectory
/*!
 * \returns An allocated and default initialized GSD trajectory
 */
static gsd_trajectory_t* allocate_gsd_trajectory()
    {
    gsd_trajectory_t* gsd = (gsd_trajectory_t*)calloc(1, sizeof(gsd_trajectory_t));
    if (!gsd)
        return NULL;

    // try allocating memory first
    gsd->handle = (gsd_handle_t*)malloc(sizeof(gsd_handle_t));
    gsd->typemap = allocate_typemap(0);
    gsd->bondmap = allocate_typemap(0);
    if (!gsd->handle || !gsd->typemap || !gsd->bondmap)
        {
        SAFE_FREE(gsd->handle);
        free_typemap(gsd->typemap);
        free_typemap(gsd->bondmap);
        SAFE_FREE(gsd);
        return NULL;
        }

    // finish default initializations
    gsd->is_open = false;
    gsd->frame = 0;
    gsd->numframes = 0;
    gsd->natoms = 0;

    gsd->nbonds = 0;
    gsd->bond_from = NULL;
    gsd->bond_to = NULL;
    gsd->bond_type = NULL;

    return gsd;
    }

//! Destructor for GSD trajectory
/*!
 * \param gsd GSD trajectory object
 *
 * \post All memory is freed and \a gsd is set to NULL.
 *
 * The GSD file handle is closed if it was opened, internal pointers to memory are freed, and
 * the trajectory memory is deallocated.
 *
 * This function is safe to call even if \a gsd is not allocated.
 */
static void free_gsd_trajectory(gsd_trajectory_t* gsd)
    {
    if (!gsd)
        return;

    // gsd_open closes the file itself when it fails, so only close a handle that opened
    if (gsd->handle && gsd->is_open)
        {
        gsd_close(gsd->handle);
        }
    SAFE_FREE(gsd->handle);

    free_typemap(gsd->typemap);
    free_typemap(gsd->bondmap);

    SAFE_FREE(gsd->bond_from);
    SAFE_FREE(gsd->bond_to);
    SAFE_FREE(gsd->bond_type);

    SAFE_FREE(gsd);
    }

//! Element types accepted for a chunk
/*!
 * The HOOMD schema fixes the element type of each chunk, but writers differ in signedness
 * (gsd.hoomd stores type names as int8 and bond members as int32), so integers of either sign
 * are accepted and their values checked against the range they must fall in.
 */
typedef enum
{
    CHUNK_INT32,   //!< 32-bit integer of either sign: counts, type ids, particle indices
    CHUNK_INT64,   //!< 64-bit integer of either sign: timestep
    CHUNK_FLOAT32, //!< 32-bit floating point
    CHUNK_FLOAT64, //!< 64-bit floating point
    CHUNK_BYTES    //!< 8-bit characters: type names
} chunk_kind_t;

//! Test whether a GSD element type is one of the types accepted for \a kind
static bool chunk_type_is(uint8_t type, chunk_kind_t kind)
    {
    switch (kind)
        {
    case CHUNK_INT32:
        return type == GSD_TYPE_UINT32 || type == GSD_TYPE_INT32;
    case CHUNK_INT64:
        return type == GSD_TYPE_UINT64 || type == GSD_TYPE_INT64;
    case CHUNK_FLOAT32:
        return type == GSD_TYPE_FLOAT;
    case CHUNK_FLOAT64:
        return type == GSD_TYPE_DOUBLE;
    case CHUNK_BYTES:
        return type == GSD_TYPE_UINT8 || type == GSD_TYPE_INT8 || type == GSD_TYPE_CHARACTER;
        }
    return false;
    }

//! Check that a chunk's data lies inside the file, before anything is allocated for it
/*!
 * \param handle Pointer to the GSD file handle
 * \param entry The chunk's index entry
 * \param name Name of the chunk, for the message
 * \param frame Frame index, for the message
 *
 * \returns GSD_SUCCESS, or GSD_ERROR_FILE_CORRUPT if the chunk runs past the end of the file.
 *
 * gsd_read_chunk checks this as well, but only after the caller has allocated what the index entry
 * claims, which a small malformed file can make arbitrarily large.
 */
static int check_chunk_fits(gsd_handle_t* handle,
                            const struct gsd_index_entry* entry,
                            const char* name,
                            uint64_t frame)
    {
    const uint64_t file_size = handle->file_size > 0 ? (uint64_t)handle->file_size : 0;
    size_t size = 0;
    if (entry->location < 0 || (uint64_t)entry->location > file_size
        || safe_multiply_size(entry->N,
                              entry->M,
                              gsd_sizeof_type((enum gsd_type)entry->type),
                              &size)
               != 0
        || size > file_size - (uint64_t)entry->location)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Chunk '%s' in frame %llu runs past the end of the file.\n",
                      name,
                      (unsigned long long)frame);
        return GSD_ERROR_FILE_CORRUPT;
        }
    return GSD_SUCCESS;
    }

//! Find a chunk in the GSD file and check its shape and element type
/*!
 * \param handle Pointer to the GSD file handle
 * \param frame Frame index
 * \param name Name of chunk to find
 * \param expected_N Expected number of elements in first dimension
 * \param expected_M Expected number of elements in second dimension
 * \param kind Element types accepted
 * \param entry The chunk's index entry (output, may be NULL)
 *
 * \returns GSD_SUCCESS if the chunk is valid, 1 if it is missing, and GSD_ERROR_FILE_CORRUPT if
 *          it has the wrong shape or element type, or runs past the end of the file.
 */
static int find_chunk(gsd_handle_t* handle,
                      uint64_t frame,
                      const char* name,
                      size_t expected_N,
                      size_t expected_M,
                      chunk_kind_t kind,
                      const struct gsd_index_entry** entry)
    {
    const struct gsd_index_entry* found = gsd_find_chunk(handle, frame, name);
    if (entry)
        *entry = NULL;

    if (!found)
        {
        // silently ignore missing entries
        return 1;
        }
    else if (found->N != expected_N || found->M != expected_M)
        {
        vmdcon_printf(
            VMDCON_ERROR,
            "gsdplugin) Chunk '%s' in frame %llu has shape %llux%u, expected %llux%llu.\n",
            name,
            (unsigned long long)frame,
            (unsigned long long)found->N,
            (unsigned int)found->M,
            (unsigned long long)expected_N,
            (unsigned long long)expected_M);
        return GSD_ERROR_FILE_CORRUPT;
        }
    else if (!chunk_type_is(found->type, kind))
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Chunk '%s' in frame %llu has the wrong element type (%u).\n",
                      name,
                      (unsigned long long)frame,
                      (unsigned int)found->type);
        return GSD_ERROR_FILE_CORRUPT;
        }
    else if (check_chunk_fits(handle, found, name, frame) != GSD_SUCCESS)
        {
        return GSD_ERROR_FILE_CORRUPT;
        }

    if (entry)
        *entry = found;
    return GSD_SUCCESS;
    }

//! Read a chunk from the GSD file
/*!
 * \param handle Pointer to the GSD file handle
 * \param data Array to write the data into, which holds \a expected_N x \a expected_M elements
 * \param frame Frame index
 * \param name Name of chunk to read
 * \param expected_N Expected number of elements in first dimension
 * \param expected_M Expected number of elements in second dimension
 * \param kind Element types accepted, which must all have the size of the elements of \a data
 *
 * \returns gsd_error if entry exists, and 1 otherwise.
 */
static int read_chunk(gsd_handle_t* handle,
                      void* data,
                      uint64_t frame,
                      const char* name,
                      size_t expected_N,
                      size_t expected_M,
                      chunk_kind_t kind)
    {
    const struct gsd_index_entry* entry = NULL;
    int retval = find_chunk(handle, frame, name, expected_N, expected_M, kind, &entry);
    if (retval != GSD_SUCCESS)
        return retval;

    retval = gsd_read_chunk(handle, data, entry);
    if (retval == GSD_ERROR_IO)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Chunk '%s' : %s\n", name, strerror(errno));
        }
    else if (retval != GSD_SUCCESS)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error reading chunk '%s'\n", name);
        }

    return retval;
    }

//! Read a floating-point chunk from the GSD file as 32-bit floats
/*!
 * \param handle Pointer to the GSD file handle
 * \param values Array of \a N x \a M floats to fill (output)
 * \param frame Frame index
 * \param name Name of chunk to read
 * \param N Expected number of elements in first dimension
 * \param M Expected number of elements in second dimension
 * \param buffer Temporary memory for 64-bit values
 * \param buffer_capacity Number of bytes \a buffer can hold
 *
 * \returns gsd_error if entry exists, and 1 otherwise.
 *
 * The chunk may hold 32-bit floats, or 64-bit floats (HOOMD schema 2), which are converted.
 */
static int read_float_chunk(gsd_handle_t* handle,
                            float* values,
                            uint64_t frame,
                            const char* name,
                            size_t N,
                            size_t M,
                            void** buffer,
                            size_t* buffer_capacity)
    {
    const struct gsd_index_entry* entry = gsd_find_chunk(handle, frame, name);
    if (!entry)
        return 1;

    // 32-bit floats are read in place, and read_chunk rejects anything else that is not 64-bit
    if (entry->type != GSD_TYPE_DOUBLE)
        return read_chunk(handle, values, frame, name, N, M, CHUNK_FLOAT32);

    size_t count = 0;
    if (safe_multiply_size(N, M, 1, &count) != 0
        || resize(buffer, buffer_capacity, N, M, sizeof(double)) != 0)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error allocating buffer for chunk '%s'\n", name);
        return GSD_ERROR_MEMORY_ALLOCATION_FAILED;
        }

    int retval = read_chunk(handle, *buffer, frame, name, N, M, CHUNK_FLOAT64);
    if (retval == GSD_SUCCESS)
        {
        const double* doubles = (const double*)*buffer;
        for (size_t i = 0; i < count; ++i)
            {
            values[i] = (float)doubles[i];
            }
        }
    return retval;
    }

//! Read a list of names, such as particle or bond types, from frame 0
/*!
 * \param handle Pointer to the GSD file handle
 * \param name Name of the chunk, which holds N names in M bytes each
 * \param max_length Longest name to keep, or 0 to keep names whole
 * \param map Names (output)
 *
 * \returns gsd_error if entry exists, and 1 otherwise.
 *
 * Names are stored as NULL terminated strings. Longer names are truncated to \a max_length.
 */
static int read_name_list(gsd_handle_t* handle, const char* name, size_t max_length, typemap_t* map)
    {
    const struct gsd_index_entry* entry = gsd_find_chunk(handle, 0, name);
    if (!entry)
        return 1;

    // the chunk must hold bytes, because the buffer below holds N*M bytes
    if (!chunk_type_is(entry->type, CHUNK_BYTES) || entry->N == 0 || entry->N > INT_MAX
        || entry->M == 0)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Chunk '%s' is not a list of names\n", name);
        return GSD_ERROR_FILE_CORRUPT;
        }
    if (check_chunk_fits(handle, entry, name, 0) != GSD_SUCCESS)
        return GSD_ERROR_FILE_CORRUPT;

    char* data = (char*)safe_malloc(entry->N, entry->M, sizeof(char));
    if (!data)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error allocating buffer for '%s'\n", name);
        return GSD_ERROR_MEMORY_ALLOCATION_FAILED;
        }

    int retval = gsd_read_chunk(handle, data, entry);
    if (retval == GSD_ERROR_IO)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Names '%s' : %s\n", name, strerror(errno));
        SAFE_FREE(data);
        return retval;
        }
    else if (retval != GSD_SUCCESS)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error reading names '%s'\n", name);
        SAFE_FREE(data);
        return retval;
        }

    if (reallocate_typemap(map, (int)entry->N) != 0)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error allocating memory for names '%s'\n", name);
        SAFE_FREE(data);
        return GSD_ERROR_MEMORY_ALLOCATION_FAILED;
        }

    bool truncated = false;
    for (int i = 0; i < map->ntypes; ++i)
        {
        const char* source = data + (size_t)i * entry->M;
        size_t length = strnlen(source, entry->M);
        if (max_length > 0 && length > max_length)
            {
            length = max_length;
            truncated = true;
            }

        map->type[i] = (char*)malloc(length + 1);
        if (!map->type[i])
            {
            vmdcon_printf(VMDCON_ERROR,
                          "gsdplugin) Error allocating memory for names '%s'\n",
                          name);
            reallocate_typemap(map, 0);
            SAFE_FREE(data);
            return GSD_ERROR_MEMORY_ALLOCATION_FAILED;
            }
        memcpy(map->type[i], source, length);
        map->type[i][length] = '\0';
        }
    SAFE_FREE(data);

    if (truncated)
        {
        vmdcon_printf(VMDCON_WARN,
                      "gsdplugin) Names in '%s' cannot exceed %d characters, truncating\n",
                      name,
                      (int)max_length);
        }

    return GSD_SUCCESS;
    }

//! Open the GSD file for reading
/*!
 * \param filename GSD filename
 * \param filetype VMD supplied filetype (unused)
 * \param natoms Number of atoms in trajectory
 *
 * \returns A pointer to a GSD trajectory object with an open file handle.
 *
 * A GSD trajectory is allocated, and a file handle is safely opened. The number
 * of frames and number of particles in the GSD file are read.
 * Although GSD supports changing number of particles, VMD does not, so \a natoms
 * will be set from the value of N stored in frame 0. Frame 0 must hold a position
 * for each particle, because VMD allocates for every particle before it reads anything
 * else: a count that nothing in the file backs could ask for gigabytes.
 */
static void* open_gsd_read(const char* filename, const char* filetype, int* natoms)
    {
    if (!filename || !natoms)
        return NULL;
    *natoms = 0;

    gsd_trajectory_t* gsd = allocate_gsd_trajectory();
    if (!gsd)
        return NULL;

    int retval = gsd_open(gsd->handle, filename, GSD_OPEN_READONLY);
    if (retval == GSD_ERROR_IO)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) '" FILENAME_FORMAT "': %s\n",
                      filename,
                      strerror(errno));
        }
    else if (retval == GSD_ERROR_NOT_A_GSD_FILE)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) '" FILENAME_FORMAT "' is not a valid GSD file\n",
                      filename);
        }
    else if (retval == GSD_ERROR_INVALID_GSD_FILE_VERSION)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Invalid GSD file version in '" FILENAME_FORMAT "'\n",
                      filename);
        }
    else if (retval == GSD_ERROR_FILE_CORRUPT)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Corrupt GSD file '" FILENAME_FORMAT "'\n",
                      filename);
        }
    else if (retval == GSD_ERROR_MEMORY_ALLOCATION_FAILED)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Unable to allocate memory opening '" FILENAME_FORMAT "'\n",
                      filename);
        }
    else if (retval != GSD_SUCCESS)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error opening '" FILENAME_FORMAT "'\n", filename);
        }
    // safe free and return in all cases of error
    if (retval != GSD_SUCCESS)
        {
        free_gsd_trajectory(gsd);
        return NULL;
        }
    gsd->is_open = true;

    // validate schema
    if (strcmp(gsd->handle->header.schema, "hoomd") != 0)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Invalid schema in '" FILENAME_FORMAT "', expecting 'hoomd'\n",
                      filename);
        free_gsd_trajectory(gsd);
        return NULL;
        }
    if (gsd->handle->header.schema_version >= gsd_make_version(3, 0))
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Invalid schema version in '" FILENAME_FORMAT
                      "', expecting >=1, <3\n",
                      filename);
        free_gsd_trajectory(gsd);
        return NULL;
        }

    // validate that at least one frame is written, and no more than VMD can count
    const uint64_t numframes = gsd_get_nframes(gsd->handle);
    if (numframes == 0)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) GSD file '" FILENAME_FORMAT "' does not contain any frames\n",
                      filename);
        free_gsd_trajectory(gsd);
        return NULL;
        }
    if (numframes > INT_MAX)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) GSD file '" FILENAME_FORMAT "' has too many frames for VMD\n",
                      filename);
        free_gsd_trajectory(gsd);
        return NULL;
        }
    gsd->numframes = (int)numframes;

    // read the number of particles, which VMD holds in an int
    uint32_t N = 0;
    retval = read_chunk(gsd->handle, &N, 0, "particles/N", 1, 1, CHUNK_INT32);
    if (retval != GSD_SUCCESS && retval != 1)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Cannot read the number of particles in '" FILENAME_FORMAT "'\n",
                      filename);
        free_gsd_trajectory(gsd);
        return NULL;
        }
    if (N == 0)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) No particles found in first frame of '" FILENAME_FORMAT "'\n",
                      filename);
        free_gsd_trajectory(gsd);
        return NULL;
        }
    if (N > INT_MAX)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) '" FILENAME_FORMAT "' has %u particles, more than VMD can hold\n",
                      filename,
                      (unsigned int)N);
        free_gsd_trajectory(gsd);
        return NULL;
        }

    // frame 0's positions may be 32-bit or, in HOOMD schema 2, 64-bit floats
    const struct gsd_index_entry* positions = gsd_find_chunk(gsd->handle, 0, "particles/position");
    retval = 1;
    if (positions)
        {
        retval = find_chunk(gsd->handle,
                            0,
                            "particles/position",
                            N,
                            3,
                            positions->type == GSD_TYPE_DOUBLE ? CHUNK_FLOAT64 : CHUNK_FLOAT32,
                            NULL);
        }
    if (retval != GSD_SUCCESS)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) '" FILENAME_FORMAT
                      "' does not hold a position for each of its %u particles in frame 0\n",
                      filename,
                      (unsigned int)N);
        free_gsd_trajectory(gsd);
        return NULL;
        }

    gsd->natoms = (int)N;
    *natoms = gsd->natoms;

    return gsd;
    }

//! Read the type map from the GSD file into the trajectory
/*!
 * \param gsd GSD trajectory
 * \param atoms VMD atom properties
 *
 * Reads in the type map from the GSD file as NULL terminated strings, respecting
 * the maximum character length that can be accommodated by VMD. If no type map
 * is set, the default of 0 -> A is assumed, per the HOOMD-blue schema.
 *
 * \returns MOLFILE_SUCCESS on success or MOLFILE_ERROR on failure
 */
static int read_gsd_typemap(gsd_trajectory_t* gsd, molfile_atom_t* atoms)
    {
    if (!gsd || !atoms)
        return MOLFILE_ERROR;

    // type names are copied into both the name and the type of each atom
    const size_t max_name = sizeof(atoms->name);
    const size_t max_type = sizeof(atoms->type);
    const size_t max_length = ((max_name < max_type) ? max_name : max_type) - 1;

    int retval = read_name_list(gsd->handle, "particles/types", max_length, gsd->typemap);
    if (retval == 1)
        {
        // initialize default types from the HOOMD spec
        if (reallocate_typemap(gsd->typemap, 1) != 0
            || !(gsd->typemap->type[0] = (char*)malloc(2 * sizeof(char))))
            {
            vmdcon_printf(VMDCON_ERROR,
                          "gsdplugin) Error allocating memory for particle type mapping\n");
            return MOLFILE_ERROR;
            }
        memcpy(gsd->typemap->type[0], "A", 2);
        }
    else if (retval != GSD_SUCCESS)
        {
        return MOLFILE_ERROR;
        }

    return MOLFILE_SUCCESS;
    }

//! Read particle types from the GSD file
/*!
 * \param gsd GSD trajectory
 * \param atoms VMD atom properties
 *
 * \returns MOLFILE_SUCCESS on success or MOLFILE_ERROR on failure
 */
static int read_gsd_types(gsd_trajectory_t* gsd, molfile_atom_t* atoms)
    {
    if (!gsd || !atoms)
        return MOLFILE_ERROR;

    if (read_gsd_typemap(gsd, atoms) != MOLFILE_SUCCESS)
        return MOLFILE_ERROR;

    uint32_t* typeid = (uint32_t*)calloc(gsd->natoms, sizeof(uint32_t));
    if (!typeid)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error allocating buffer for partice typeids\n");
        return MOLFILE_ERROR;
        }

    // a missing typeid chunk leaves every particle with type 0
    int retval
        = read_chunk(gsd->handle, typeid, 0, "particles/typeid", gsd->natoms, 1, CHUNK_INT32);
    if (retval == GSD_SUCCESS || retval == 1)
        {
        molfile_atom_t* a = atoms;

        for (int i = 0; i < gsd->natoms; ++i, ++a)
            {
            unsigned int typeid_i = typeid[i];

            if (typeid_i >= (unsigned int)gsd->typemap->ntypes)
                {
                vmdcon_printf(VMDCON_ERROR,
                              "gsdplugin) Invalid type ID %u for particle %d (max: %d)\n",
                              typeid_i,
                              i,
                              gsd->typemap->ntypes - 1);
                SAFE_FREE(typeid);
                return MOLFILE_ERROR;
                }

            strncpy(a->name, gsd->typemap->type[typeid_i], sizeof(atoms->name));
            strncpy(a->type, gsd->typemap->type[typeid_i], sizeof(atoms->type));
            }
        }
    else
        {
        SAFE_FREE(typeid);
        return MOLFILE_ERROR;
        }

    SAFE_FREE(typeid);
    return MOLFILE_SUCCESS;
    }

//! Read particle properties from the GSD file
/*!
 * \param mydata GSD trajectory
 * \param optflags VMD optional flags (output)
 * \param atoms VMD atom properties (output)
 *
 * \returns MOLFILE_SUCCESS on success or MOLFILE_ERROR on failure
 *
 * Atom properties are first set to their default values, per the HOOMD schema,
 * and then we attempt to read the data from frame 0. Mass, charge, and diameter
 * keep their defaults when the file does not hold them; the radius is half the
 * diameter.
 *
 * \sa read_gsd_types for how types are read
 */
static int read_gsd_structure(void* mydata, int* optflags, molfile_atom_t* atoms)
    {
    gsd_trajectory_t* gsd = (gsd_trajectory_t*)mydata;
    if (!gsd || !optflags || !atoms)
        return MOLFILE_ERROR;

    // loop through the atoms and fill in with defaults per the HOOMD GSD schema
    for (int i = 0; i < gsd->natoms; ++i)
        {
        molfile_atom_t* a = &atoms[i];
        strncpy(a->name, "A\0", sizeof(atoms->name));
        strncpy(a->type, "A\0", sizeof(atoms->type));
        a->resname[0] = '\0';
        a->resid = 0;
        a->segid[0] = '\0';
        a->chain[0] = '\0';

        a->mass = 1.0f;
        a->charge = 0.0f;
        a->radius = 0.5f;
        }
    *optflags = MOLFILE_MASS | MOLFILE_CHARGE | MOLFILE_RADIUS;

    // map the particle types
    if (read_gsd_types(gsd, atoms) != MOLFILE_SUCCESS)
        return MOLFILE_ERROR;

    // per-particle values, and temporary memory for 64-bit values
    float* values = (float*)safe_malloc(gsd->natoms, 1, sizeof(float));
    void* buffer = NULL;
    size_t buffer_capacity = 0;
    if (!values)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Error allocating buffer for particle properties\n");
        return MOLFILE_ERROR;
        }

    // mass
    int retval = read_float_chunk(gsd->handle,
                                  values,
                                  0,
                                  "particles/mass",
                                  gsd->natoms,
                                  1,
                                  &buffer,
                                  &buffer_capacity);
    if (retval == GSD_SUCCESS)
        {
        for (int i = 0; i < gsd->natoms; ++i)
            {
            atoms[i].mass = values[i];
            }
        }

    // charge
    if (retval == GSD_SUCCESS || retval == 1)
        {
        retval = read_float_chunk(gsd->handle,
                                  values,
                                  0,
                                  "particles/charge",
                                  gsd->natoms,
                                  1,
                                  &buffer,
                                  &buffer_capacity);
        if (retval == GSD_SUCCESS)
            {
            for (int i = 0; i < gsd->natoms; ++i)
                {
                atoms[i].charge = values[i];
                }
            }
        }

    // radius, from HOOMD's diameter
    if (retval == GSD_SUCCESS || retval == 1)
        {
        retval = read_float_chunk(gsd->handle,
                                  values,
                                  0,
                                  "particles/diameter",
                                  gsd->natoms,
                                  1,
                                  &buffer,
                                  &buffer_capacity);
        if (retval == GSD_SUCCESS)
            {
            for (int i = 0; i < gsd->natoms; ++i)
                {
                atoms[i].radius = 0.5f * values[i];
                }
            }
        }

    SAFE_FREE(values);
    SAFE_FREE(buffer);
    return (retval == GSD_SUCCESS || retval == 1) ? MOLFILE_SUCCESS : MOLFILE_ERROR;
    }

//! Read the bonds from the GSD file into the trajectory
/*!
 * \param mydata GSD trajectory
 * \param nbonds Pointer to VMD number of bonds (output)
 * \param from Pointer to list of first atom in bonds, 1-indexed (output)
 * \param to Point to list of second atom in bonds, 1-indexed (output)
 * \param bondorder Pointer to bond order values (output)
 * \param bondtype Pointer to list of type of each bond (output)
 * \param nbondtypes Pointer to VMD number of bond types (output)
 * \param bondtypename Pointer to VMD list of bond type names (output)
 *
 * \returns MOLFILE_SUCCESS on success or MOLFILE_ERROR on failure
 *
 * HOOMD GSD does not supply any bond order data, so \a bondorder is set to
 * a NULL pointer. Bonds are read in, checked against the number of particles,
 * and converted to VMD 1-indexing. Bond names are read in using a typemap_t,
 * and are stored in the GSD trajectory \a mydata. Each bond's type is read
 * from its type id, which defaults to 0; a file without bond type names gives
 * no types, and \a bondtype is set to a NULL pointer.
 */
static int read_gsd_bonds(void* mydata,
                          int* nbonds,
                          int** from,
                          int** to,
                          float** bondorder,
                          int** bondtype,
                          int* nbondtypes,
                          char*** bondtypename)
    {
    // gsd does not supply a bond order
    *bondorder = NULL;

    // default is to not supply any bonds
    *nbonds = 0;
    *from = NULL;
    *to = NULL;
    *bondtype = NULL;
    *nbondtypes = 0;
    *bondtypename = NULL;

    // check number of bonds and exit early if no bonds are present, or on read error
    gsd_trajectory_t* gsd = (gsd_trajectory_t*)mydata;
    uint32_t N = 0;
    int retval = read_chunk(gsd->handle, &N, 0, "bonds/N", 1, 1, CHUNK_INT32);
    if (retval == 1 || (retval == GSD_SUCCESS && N == 0))
        {
        // return successfully if bonds are not present in the file
        return MOLFILE_SUCCESS;
        }
    else if (retval != GSD_SUCCESS)
        {
        // exit with read error
        return MOLFILE_ERROR;
        }
    if (N > INT_MAX)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) %u bonds is more than VMD can hold\n", N);
        return MOLFILE_ERROR;
        }

    // check the bond members before allocating for them, so a false count cannot force a large
    // allocation
    retval = find_chunk(gsd->handle, 0, "bonds/group", N, 2, CHUNK_INT32, NULL);
    if (retval == 1)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) 'bonds/N' is %u but 'bonds/group' is missing\n", N);
        }
    if (retval != GSD_SUCCESS)
        {
        return MOLFILE_ERROR;
        }

    // acquire the bondname map
    retval = read_name_list(gsd->handle, "bonds/types", 0, gsd->bondmap);
    if (retval != GSD_SUCCESS && retval != 1)
        {
        return MOLFILE_ERROR;
        }

    // read in the bonds, and remap them with 1-indexing
    uint32_t* bonds = (uint32_t*)safe_malloc(N, 2, sizeof(uint32_t));
    gsd->bond_from = (int*)safe_malloc(N, 1, sizeof(int));
    gsd->bond_to = (int*)safe_malloc(N, 1, sizeof(int));
    if (!bonds || !gsd->bond_from || !gsd->bond_to)
        {
        vmdcon_printf(VMDCON_ERROR, "gsdplugin) Failed to allocate memory for bonds\n");
        SAFE_FREE(bonds);
        SAFE_FREE(gsd->bond_from);
        SAFE_FREE(gsd->bond_to);
        return MOLFILE_ERROR;
        }

    retval = read_chunk(gsd->handle, bonds, 0, "bonds/group", N, 2, CHUNK_INT32);
    for (uint32_t i = 0; retval == GSD_SUCCESS && i < N; ++i)
        {
        // particle indices are below natoms, which is at most INT_MAX, so adding 1 cannot overflow
        const uint32_t first = bonds[2 * i];
        const uint32_t second = bonds[2 * i + 1];
        if (first >= (uint32_t)gsd->natoms || second >= (uint32_t)gsd->natoms)
            {
            vmdcon_printf(VMDCON_ERROR,
                          "gsdplugin) Bond %u joins particles %u and %u, but there are only %d\n",
                          i,
                          first,
                          second,
                          gsd->natoms);
            retval = GSD_ERROR_FILE_CORRUPT;
            break;
            }
        gsd->bond_from[i] = (int)first + 1;
        gsd->bond_to[i] = (int)second + 1;
        }
    SAFE_FREE(bonds);

    // the type of each bond, which defaults to the first; the schema's default list of bond types
    // is empty, so without type names bonds have no type
    if (retval == GSD_SUCCESS && gsd->bondmap->ntypes > 0)
        {
        gsd->bond_type = (int*)calloc(N, sizeof(int));
        if (!gsd->bond_type)
            {
            vmdcon_printf(VMDCON_ERROR, "gsdplugin) Failed to allocate memory for bond types\n");
            retval = GSD_ERROR_MEMORY_ALLOCATION_FAILED;
            }
        else
            {
            retval = read_chunk(gsd->handle, gsd->bond_type, 0, "bonds/typeid", N, 1, CHUNK_INT32);
            if (retval == 1)
                retval = GSD_SUCCESS;
            }
        for (uint32_t i = 0; retval == GSD_SUCCESS && i < N; ++i)
            {
            const unsigned int typeid_i = (unsigned int)gsd->bond_type[i];
            if (typeid_i >= (unsigned int)gsd->bondmap->ntypes)
                {
                vmdcon_printf(VMDCON_ERROR,
                              "gsdplugin) Invalid type ID %u for bond %u (max: %d)\n",
                              typeid_i,
                              i,
                              gsd->bondmap->ntypes - 1);
                retval = GSD_ERROR_FILE_CORRUPT;
                }
            }
        }

    if (retval != GSD_SUCCESS)
        {
        SAFE_FREE(gsd->bond_from);
        SAFE_FREE(gsd->bond_to);
        SAFE_FREE(gsd->bond_type);
        return MOLFILE_ERROR;
        }

    // successful read, so set pointers now
    gsd->nbonds = (int)N;
    *nbonds = gsd->nbonds;
    *from = gsd->bond_from;
    *to = gsd->bond_to;
    *bondtype = gsd->bond_type;
    *nbondtypes = gsd->bondmap->ntypes;
    *bondtypename = gsd->bondmap->type;

    return MOLFILE_SUCCESS;
    }

//! Reads metadata about the GSD trajectory
/*!
 * \param mydata GSD trajectory
 * \param meta VMD trajectory metadata (output)
 *
 * The count of frames is set from the GSD trajectory. Velocities are reported
 * if any frame has them. Frame 0 often has none even so: gsd.hoomd leaves out
 * chunks that hold the schema's default, so a system started at rest has
 * velocities only in later frames. A frame without velocities reads those of
 * frame 0, or zero.
 *
 * \returns MOLFILE_SUCCESS
 */
static int read_gsd_timestep_metadata(void* mydata, molfile_timestep_metadata_t* meta)
    {
    gsd_trajectory_t* gsd = (gsd_trajectory_t*)mydata;

    meta->count = gsd->numframes;

    // the file's list of chunk names covers every frame; it matches names by prefix
    meta->has_velocities = 0;
    const char* name = NULL;
    while ((name = gsd_find_matching_chunk_name(gsd->handle, "particles/velocity", name)) != NULL)
        {
        if (strcmp(name, "particles/velocity") == 0)
            {
            meta->has_velocities = 1;
            break;
            }
        }

    return MOLFILE_SUCCESS;
    }

//! Angle in degrees from its cosine
/*!
 * The cosine is clamped to [-1, 1], which rounding can leave it just outside when box vectors are
 * nearly parallel, so that acos does not return NaN.
 */
static float angle_from_cosine(double cosine)
    {
    if (cosine > 1.0)
        cosine = 1.0;
    else if (cosine < -1.0)
        cosine = -1.0;
    return (float)(acos(cosine) * (180. / M_PI));
    }

//! Reads the current frame of the GSD trajectory into a VMD timestep
/*!
 * \param gsd GSD trajectory
 * \param natoms Number of atoms VMD expects in the frame
 * \param ts VMD timestep data (output)
 * \param buffer Temporary memory for 64-bit values
 * \param buffer_capacity Number of bytes \a buffer can hold
 *
 * \returns MOLFILE_SUCCESS on success, and MOLFILE_ERROR on failure.
 *
 * \sa read_gsd_timestep
 */
static int read_gsd_frame(gsd_trajectory_t* gsd,
                          int natoms,
                          molfile_timestep_t* ts,
                          void** buffer,
                          size_t* buffer_capacity)
    {
    // read the number of particles as a sanity check
    uint32_t cur_natoms = 0;
    int retval = read_chunk(gsd->handle, &cur_natoms, gsd->frame, "particles/N", 1, 1, CHUNK_INT32);
    if (retval == 1)
        {
        retval = read_chunk(gsd->handle, &cur_natoms, 0, "particles/N", 1, 1, CHUNK_INT32);
        }
    if (retval != GSD_SUCCESS)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Error reading number of particles from frame %d, aborting.\n",
                      gsd->frame);
        return MOLFILE_ERROR;
        }
    else if (cur_natoms != (uint32_t)gsd->natoms)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) VMD does not support changing number of particles (%u in "
                      "frame %d, but %d in frame 0), aborting.\n",
                      cur_natoms,
                      gsd->frame,
                      gsd->natoms);
        return MOLFILE_ERROR;
        }
    else if (natoms != gsd->natoms)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) The file has %d particles, but VMD expects %d, aborting.\n",
                      gsd->natoms,
                      natoms);
        return MOLFILE_ERROR;
        }

    // read frame timestep, defaulting to frame 0, then to the schema's default of zero
    uint64_t timestep = 0;
    retval
        = read_chunk(gsd->handle, &timestep, gsd->frame, "configuration/step", 1, 1, CHUNK_INT64);
    if (retval == 1)
        {
        retval = read_chunk(gsd->handle, &timestep, 0, "configuration/step", 1, 1, CHUNK_INT64);
        }
    if (retval == GSD_SUCCESS || retval == 1)
        {
        ts->physical_time = (double)timestep;
        }
    else
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Error reading timestep from frame %d, aborting.\n",
                      gsd->frame);
        return MOLFILE_ERROR;
        }

    // read the box, defaulting to frame 0, then to the schema's default, and convert tilt factors
    // to angles
    float box[6] = {1.0f, 1.0f, 1.0f, 0.0f, 0.0f, 0.0f}; // default box specification
    retval = read_float_chunk(gsd->handle,
                              box,
                              gsd->frame,
                              "configuration/box",
                              6,
                              1,
                              buffer,
                              buffer_capacity);
    if (retval == 1)
        {
        retval = read_float_chunk(gsd->handle,
                                  box,
                                  0,
                                  "configuration/box",
                                  6,
                                  1,
                                  buffer,
                                  buffer_capacity);
        }
    if (retval != GSD_SUCCESS && retval != 1)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Error reading box from frame %d, aborting.\n",
                      gsd->frame);
        return MOLFILE_ERROR;
        }

    if (box[3] != 0.0f || box[4] != 0.0f || box[5] != 0.0f)
        {
        // define lattice constants in terms of box size and tilt factors
        const double xy = (double)box[3];
        const double xz = (double)box[4];
        const double yz = (double)box[5];
        const double norm1 = sqrt(1.0 + xy * xy);
        const double norm2 = sqrt(1.0 + xz * xz + yz * yz);

        ts->A = box[0];
        ts->B = (float)(norm1 * box[1]);
        ts->C = (float)(norm2 * box[2]);

        // need to resolve the tilt factors into angles
        ts->alpha = angle_from_cosine((xy * xz + yz) / (norm1 * norm2));
        ts->beta = angle_from_cosine(xz / norm2);
        ts->gamma = angle_from_cosine(xy / norm1);
        }
    else // orthorhombic
        {
        ts->A = box[0];
        ts->B = box[1];
        ts->C = box[2];
        ts->alpha = 90.0f;
        ts->beta = 90.0f;
        ts->gamma = 90.0f;
        }

    // read positions, defaulting to frame 0: gsd.hoomd leaves out positions that equal frame 0's
    retval = read_float_chunk(gsd->handle,
                              ts->coords,
                              gsd->frame,
                              "particles/position",
                              gsd->natoms,
                              3,
                              buffer,
                              buffer_capacity);
    if (retval == 1)
        {
        retval = read_float_chunk(gsd->handle,
                                  ts->coords,
                                  0,
                                  "particles/position",
                                  gsd->natoms,
                                  3,
                                  buffer,
                                  buffer_capacity);
        }
    if (retval != GSD_SUCCESS)
        {
        vmdcon_printf(VMDCON_ERROR,
                      "gsdplugin) Error reading particle positions from frame %d, aborting.\n",
                      gsd->frame);
        return MOLFILE_ERROR;
        }

    // read frame velocities, defaulting to frame 0, then to the schema's default of zero
    if (ts->velocities != NULL)
        {
        retval = read_float_chunk(gsd->handle,
                                  ts->velocities,
                                  gsd->frame,
                                  "particles/velocity",
                                  gsd->natoms,
                                  3,
                                  buffer,
                                  buffer_capacity);
        if (retval == 1)
            {
            retval = read_float_chunk(gsd->handle,
                                      ts->velocities,
                                      0,
                                      "particles/velocity",
                                      gsd->natoms,
                                      3,
                                      buffer,
                                      buffer_capacity);
            }
        if (retval == 1)
            {
            memset(ts->velocities, 0, (size_t)gsd->natoms * 3 * sizeof(float));
            retval = GSD_SUCCESS;
            }
        if (retval != GSD_SUCCESS)
            {
            vmdcon_printf(VMDCON_ERROR,
                          "gsdplugin) Error reading particle velocities from frame %d, aborting.\n",
                          gsd->frame);
            return MOLFILE_ERROR;
            }
        }

    return MOLFILE_SUCCESS;
    }

//! Reads a timestep (frame) from the GSD trajectory
/*!
 * \param mydata GSD trajectory
 * \param natoms Number of atoms VMD expects in the frame
 * \param ts VMD timestep data (output)
 *
 * \returns MOLFILE_SUCCESS on success, MOLFILE_EOF when the last frame is read,
 *          and MOLFILE_ERROR on failure.
 *
 * If \a ts is a valid pointer and EOF has not been reached, the current frame is
 * read out of the GSD file. Because VMD only supports constant number of particles
 * (but GSD supports a changing number), the number of particles in the frame is
 * checked to ensure that it agrees with the number found in the first frame. An
 * error is reported if the number of particles changes.
 *
 * The timestep (integer) is reported as the "physical time" of the current frame.
 * The simulation box is also reported for each frame, and is converted from
 * HOOMD's triclinic tilt factors to the angles required by VMD. A frame without a
 * step or a box takes frame 0's, and failing that the schema's default: step 0,
 * and a cube of edge 1. Particle positions are read for each frame, and default
 * to frame 0.
 * The velocities are optionally (but in practice basically always) read from the
 * file, and default to frame 0, then to zero.
 *
 * If \a ts is NULL, then the frame is simply skipped. In both cases, the frame
 * counter is advanced in \a mydata.
 *
 * \note MOLFILE_EOF and MOLFILE_ERROR currently take the same value, so VMD
 *       cannot distinguish the two in the return value.
 */
static int read_gsd_timestep(void* mydata, int natoms, molfile_timestep_t* ts)
    {
    gsd_trajectory_t* gsd = (gsd_trajectory_t*)mydata;

    if (gsd->frame >= gsd->numframes)
        return MOLFILE_EOF;

    int retval = MOLFILE_SUCCESS;
    if (ts)
        {
        // temporary memory for 64-bit values
        void* buffer = NULL;
        size_t buffer_capacity = 0;
        retval = read_gsd_frame(gsd, natoms, ts, &buffer, &buffer_capacity);
        SAFE_FREE(buffer);
        }

    // advance even after an error, so that the next call moves on to the next frame
    ++gsd->frame;

    return retval;
    }

//! Closes the GSD file for reading
/*!
 * \param mydata GSD trajectory
 *
 * \post All data stored in GSD trajectory is freed.
 *
 * \sa free_gsd_trajectory
 */
static void close_gsd_read(void* mydata)
    {
    free_gsd_trajectory((gsd_trajectory_t*)mydata);
    }

/* plugin registration */
//! Plugin object
static molfile_plugin_t plugin;

//! VMD plugin initialization
VMDPLUGIN_API int VMDPLUGIN_init()
    {
    memset(&plugin, 0, sizeof(molfile_plugin_t));
    plugin.abiversion = vmdplugin_ABIVERSION;
    plugin.type = MOLFILE_PLUGIN_TYPE;
    plugin.name = "gsd";
    plugin.prettyname = "HOOMD-blue GSD File";
    plugin.author = "Michael P. Howard";
    plugin.majorv = 0;
    plugin.minorv = 6;
#ifdef _WIN32
    plugin.is_reentrant = VMDPLUGIN_THREADUNSAFE;
#else
    plugin.is_reentrant = VMDPLUGIN_THREADSAFE;
#endif
    plugin.filename_extension = "gsd";

    plugin.open_file_read = open_gsd_read;
    plugin.read_structure = read_gsd_structure;
    plugin.read_bonds = read_gsd_bonds;
    plugin.read_next_timestep = read_gsd_timestep;
    plugin.read_timestep_metadata = read_gsd_timestep_metadata;
    plugin.close_file_read = close_gsd_read;
    return VMDPLUGIN_SUCCESS;
    }

//! VMD plugin registration
VMDPLUGIN_API int VMDPLUGIN_register(void* v, vmdplugin_register_cb cb)
    {
    (*cb)(v, (vmdplugin_t*)&plugin);
    return VMDPLUGIN_SUCCESS;
    }

//! VMD plugin finalization
VMDPLUGIN_API int VMDPLUGIN_fini()
    {
    return VMDPLUGIN_SUCCESS;
    }
