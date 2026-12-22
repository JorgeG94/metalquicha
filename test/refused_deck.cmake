# Run a deck the program refuses, with its output going to a file, and check
# both halves of a refusal: the reason is in the file, and the exit status is
# not zero.
#
# cmake -DMQC=<mqc> -DDECK=<deck.json> -DLOG=<file> -DEXPECTED=<text> -P
# refused_deck.cmake
#
# A script because ctest cannot ask for both at once: PASS_REGULAR_EXPRESSION
# replaces the exit status check rather than adding to it. The file matters too:
# standard output is block-buffered there, which is where MPI_ABORT once
# discarded the reason.

# Set, it would hide the very thing being tested.
unset(ENV{GFORTRAN_UNBUFFERED_ALL})

execute_process(
  COMMAND "${MQC}" "${DECK}"
  RESULT_VARIABLE status
  OUTPUT_FILE "${LOG}"
  ERROR_FILE "${LOG}")
file(READ "${LOG}" output)

if(status STREQUAL "0")
  message(FATAL_ERROR "a refused deck exited 0:\n${output}")
endif()

string(FIND "${output}" "${EXPECTED}" found)
if(found EQUAL -1)
  message(FATAL_ERROR "exit status ${status}, but the output never says "
                      "\"${EXPECTED}\":\n${output}")
endif()
