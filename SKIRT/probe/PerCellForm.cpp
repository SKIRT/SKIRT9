/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "PerCellForm.hpp"
#include "ColumnOutFile.hpp"
#include "Log.hpp"
#include "Parallel.hpp"
#include "ParallelFactory.hpp"
#include "ProbeFormBridge.hpp"
#include "ProcessManager.hpp"
#include "SpatialGrid.hpp"
#include "StringUtils.hpp"

////////////////////////////////////////////////////////////////////

namespace
{
    // maximum number of values calculated in parallel before the corresponding rows are written (about 64 MB)
    constexpr int maxValuesPerBlock = 8000000;
}

////////////////////////////////////////////////////////////////////

void PerCellForm::writeQuantity(const ProbeFormBridge* bridge) const
{
    // create a text column file and add the column definitions
    ColumnOutFile outfile(bridge->probe(), bridge->prefix(), bridge->description() + " per spatial cell");
    outfile.setLongDescription(StringUtils::toUpperFirst(bridge->description()) + " per spatial cell");
    outfile.addColumn("spatial cell index", "", 'd');
    bridge->addColumnDefinitions(outfile);

    // determine the number of values per cell and the number of spatial cells
    int numValues = bridge->numValues();
    int numCells = bridge->grid() ? bridge->grid()->numCells() : 0;

    // allocate room for the values of a block of cells and for a single row
    int blockSize = max(1, min(numCells, maxValuesPerBlock / numValues));
    Array blockValues(static_cast<size_t>(blockSize) * numValues);
    vector<double> columns(numValues + 1);

    // get the parallel engine and the logger
    auto parallel = bridge->probe()->find<ParallelFactory>()->parallelDistributed();
    auto log = bridge->probe()->find<Log>();
    string progress = bridge->probe()->typeAndName() + " calculated " + bridge->description() + " per spatial cell: ";
    log->infoSetElapsed(numCells);

    // process the cells in blocks
    for (int firstCell = 0; firstCell < numCells; firstCell += blockSize)
    {
        int numBlockCells = min(blockSize, numCells - firstCell);

        // calculate the values for the cells in this block in parallel, and collect them in the root process
        blockValues = 0.;
        parallel->call(numBlockCells, [bridge, &blockValues, firstCell, numValues, log, &progress](size_t firstIndex,
                                                                                                   size_t numIndices) {
            Array values(numValues);
            for (size_t i = firstIndex; i != firstIndex + numIndices; ++i)
            {
                bridge->valuesInCell(firstCell + static_cast<int>(i), values);
                for (int p = 0; p != numValues; ++p) blockValues[i * numValues + p] = values[p];
            }
            log->infoIfElapsed(progress, numIndices);
        });
        ProcessManager::sumToRoot(blockValues, true);

        // write a line for each cell in this block
        for (int i = 0; i != numBlockCells; ++i)
        {
            columns[0] = firstCell + i;
            for (int p = 0; p != numValues; ++p) columns[p + 1] = blockValues[static_cast<size_t>(i) * numValues + p];
            outfile.writeRow(columns);
        }
    }
    outfile.close();
}

////////////////////////////////////////////////////////////////////
