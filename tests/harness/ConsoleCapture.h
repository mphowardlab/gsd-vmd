// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#ifndef GSDVMD_TESTS_CONSOLE_CAPTURE_H_
#define GSDVMD_TESTS_CONSOLE_CAPTURE_H_

#include "molfile_plugin.h"

#include <string>

//! Collects the messages the plugin writes to VMD's console while it is in scope
/*!
 * VMD gives a plugin its console through cons_fputs; this installs a console that keeps the text.
 * One capture at a time: the text is shared.
 */
class ConsoleCapture
    {
    public:
    explicit ConsoleCapture(molfile_plugin_t* plugin)
        : plugin_(plugin), previous_(plugin->cons_fputs)
        {
        text().clear();
        plugin_->cons_fputs = &collect;
        }

    ~ConsoleCapture()
        {
        plugin_->cons_fputs = previous_;
        }

    //! Everything written to the console so far
    std::string messages() const
        {
        return text();
        }

    private:
    molfile_plugin_t* plugin_;
    int (*previous_)(const int, const char*);

    static std::string& text()
        {
        static std::string collected;
        return collected;
        }

    static int collect(const int, const char* message)
        {
        text() += message;
        return 0;
        }

    // not copyable: restores the plugin's console once
    ConsoleCapture(const ConsoleCapture&);
    ConsoleCapture& operator=(const ConsoleCapture&);
    };

#endif // GSDVMD_TESTS_CONSOLE_CAPTURE_H_
