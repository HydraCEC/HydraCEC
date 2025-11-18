#include "internal.h"
#include "inline.h"

void kissat_set_prs_import_clause_function(kissat *solver, 
    prs_import_clause_callback callback, void *state) {
    assert(callback != NULL);
    solver->prsImportClause = callback;
    solver->prsImportState = state;
    assert(solver->importedClause != NULL);
}

