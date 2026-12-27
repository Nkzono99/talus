#pragma once

namespace ps {
// Linux moves pages towards the processors that use them. To find out who does, it takes the access to them
// away again and again, and who touches such a page has to wait. On the Xeon Max 9480 this stopped single ranks
// for one to three milliseconds in every third step, and all other ranks with them. A process with a memory
// policy of its own is spared, also with the policy "local", which places new pages as usual: near the processor
// that uses them first. This sets that policy where the moves have nothing to offer, namely if all processors
// of this process belong to one memory node, unless there is a policy already. Threads that start later inherit it.
void keep_pages_in_place();
// The kernel may move the pages of this process.
bool pages_can_move();
} // namespace ps
