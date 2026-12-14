#ifndef SIREN_FailureLedger_H
#define SIREN_FailureLedger_H

#include <map>
#include <string>
#include <cstdint>

#include "SIREN/utilities/Errors.h"

namespace siren {
namespace injection {

// Counts injection failures by vertex depth, particle and reason, and keeps
// the message of the first failure of each kind.
struct FailureLedger {
    struct Key {
        int depth;  // 0 for the primary vertex, d for a secondary d steps below it
        // The primary's PDG code at depth 0; deeper, that of the particle whose
        // interaction produced the secondary that failed.
        int parent_or_primary_pdg;
        siren::utilities::FailureReason reason;
        bool operator<(Key const & other) const {
            if(depth != other.depth) return depth < other.depth;
            if(parent_or_primary_pdg != other.parent_or_primary_pdg) return parent_or_primary_pdg < other.parent_or_primary_pdg;
            return reason < other.reason;
        }
    };
    struct Entry {
        uint64_t count = 0;
        std::string first_message;
    };

    std::map<Key, Entry> entries;

    void Record(int depth, int parent_or_primary_pdg, siren::utilities::FailureReason reason,
                std::string const & message) {
        Entry & entry = entries[Key{depth, parent_or_primary_pdg, reason}];
        entry.count += 1;
        if(entry.count == 1) {
            entry.first_message = message;
        }
    }

    // True if a failure of this kind has been recorded.
    bool Contains(int depth, int parent_or_primary_pdg, siren::utilities::FailureReason reason) const {
        return entries.count(Key{depth, parent_or_primary_pdg, reason}) > 0;
    }

    void Clear() {
        entries.clear();
    }
};

} // namespace injection
} // namespace siren

#endif // SIREN_FailureLedger_H
