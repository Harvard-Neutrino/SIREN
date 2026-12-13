#ifndef SIREN_FailureLedger_H
#define SIREN_FailureLedger_H

#include <map>
#include <string>
#include <cstdint>

#include "SIREN/utilities/Errors.h"

namespace siren {
namespace injection {

struct FailureLedger {
    struct Key {
        int depth;  // 0 for the primary vertex, d for a secondary d steps below it
        // The primary's PDG code at depth 0. Deeper, the PDG code of the
        // particle whose interaction produced the secondary that failed.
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
        std::string first_message;  // the message of the first failure with this key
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

    void Clear() {
        entries.clear();
    }
};

} // namespace injection
} // namespace siren

#endif // SIREN_FailureLedger_H
