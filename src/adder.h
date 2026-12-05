#ifndef ADDER_H
#define ADDER_H

#include "banddata.h"
#include "predicter.h"
#include "progressbar.h"

#include "model/model.h"

#include <casacore/ms/MeasurementSets/MeasurementSet.h>

#include <casacore/casa/Arrays/Slicer.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>

#include <boost/thread/thread.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/**
 * Predicts a component model for the cross-correlations of a measurement set
 * and adds it to, subtracts it from or copies it into a column, or zeroes the
 * column.
 *
 * The rows are processed in blocks of consecutive rows. The calling thread does
 * all table access: it reads and writes each block of the column with a single
 * call, in row order, while worker threads predict the next block. Writing the
 * column once, in order, matters on parallel file systems: reading and
 * rewriting it row by row, as the predictions finished, made addmodel spend
 * most of its time on I/O.
 *
 * Autocorrelations are not predicted: they keep their values, or are zero in a
 * new column.
 */
class Adder
{
public:
    explicit Adder(size_t threadCount) :
        _addNoise(false), _columnIsNew(false), _cmode('s'),
        _noiseSigma(1.0), _threadCount(threadCount), _dataColumn("DATA")
    {
    }

    void SetMode(char mode) { _cmode = mode; }
    void SetAddNoise(bool addNoise) { _addNoise = addNoise; }
    void SetNoiseSigma(double noiseSigma) { _noiseSigma = noiseSigma; }
    void SetDataColumn(const std::string& dataColumn) { _dataColumn = dataColumn; }
    /** The column was just created, so it is written without being read: its autocorrelations become zero. */
    void SetColumnIsNew(bool columnIsNew) { _columnIsNew = columnIsNew; }

    void Add(casacore::MeasurementSet& ms, const Model& inputModel)
    {
        typedef std::complex<float> complex_t;
        typedef std::chrono::steady_clock clock;
        const clock::time_point startTime = clock::now();

        if(ms.nrow() == 0)
            throw std::runtime_error("Table has no rows (no data)");
        BandData bandData(ms.spectralWindow());
        const size_t channelCount = bandData.ChannelCount();

        casacore::ArrayColumn<complex_t> dataColumn(ms, _dataColumn);
        const casacore::IPosition dataShape = dataColumn.shape(0);
        if(dataShape.size() != 2 || dataShape[0] != 4 || size_t(dataShape[1]) != channelCount)
            throw std::runtime_error("Expecting a column with 4 polarizations and " + std::to_string(channelCount) + " channels");

        // Phase centre of the field of the first row
        casacore::ROScalarColumn<int> fieldIdColumn(ms, ms.columnName(casacore::MSMainEnums::FIELD_ID));
        const int fieldId = fieldIdColumn(0);
        std::cout << "Using FIELD_ID = " << fieldId << "\n";
        casacore::MSField fieldTable = ms.field();
        casacore::ROArrayColumn<double> phaseDirColumn(fieldTable, fieldTable.columnName(casacore::MSFieldEnums::PHASE_DIR));
        casacore::Array<double> phaseDir = phaseDirColumn(fieldId);
        casacore::Array<double>::const_iterator phaseDirIter = phaseDir.begin();
        const long double phaseCentreRA = *phaseDirIter; ++phaseDirIter;
        const long double phaseCentreDec = *phaseDirIter;

        Model model(inputModel);
        Predicter predicter(phaseCentreRA, phaseCentreDec, bandData.LowestFrequency(), bandData.HighestFrequency(), channelCount);
        predicter.Initialize(model);
        predicter.ReportSources(model);
        std::vector<double> wavelengths(channelCount);
        for(size_t ch=0; ch!=channelCount; ++ch)
            wavelengths[ch] = bandData.ChannelWavelength(ch);

        if(_addNoise)
            std::cout << "Adding noise of " << _noiseSigma << " Jy.\n";
        std::ostringstream taskDesc;
        switch(_cmode)
        {
            case 's': taskDesc << "Subtracting model with " << model.SourceCount() << " sources"; break;
            case 'a': taskDesc << "Adding model with " << model.SourceCount() << " sources"; break;
            case 'c': taskDesc << "Copying model with " << model.SourceCount() << " sources"; break;
            case 'z': taskDesc << "Zeroing"; break;
        }

        casacore::ROScalarColumn<int> ant1Column(ms, ms.columnName(casacore::MSMainEnums::ANTENNA1));
        casacore::ROScalarColumn<int> ant2Column(ms, ms.columnName(casacore::MSMainEnums::ANTENNA2));
        casacore::ROArrayColumn<double> uvwColumn(ms, ms.columnName(casacore::MSMainEnums::UVW));

        // About 8 MB of the column per block
        const size_t valuesPerRow = 4 * channelCount;
        const size_t nRow = ms.nrow();
        const size_t blockRows = std::max<size_t>(1, (8 << 20) / (sizeof(complex_t) * valuesPerRow));
        Block blocks[2];
        double ioSeconds = 0.0, waitSeconds = 0.0;
        auto seconds = [](clock::time_point from) { return std::chrono::duration<double>(clock::now() - from).count(); };

        auto readBlock = [&](Block& b, size_t startRow)
        {
            const clock::time_point t = clock::now();
            b.startRow = startRow;
            b.rowCount = std::min(blockRows, nRow - startRow);
            const casacore::Slicer rows(casacore::IPosition(1, b.startRow), casacore::IPosition(1, b.rowCount));
            ant1Column.getColumnRange(rows, b.antenna1, true);
            ant2Column.getColumnRange(rows, b.antenna2, true);
            uvwColumn.getColumnRange(rows, b.uvw, true);
            if(_columnIsNew)
            {
                b.data.resize(casacore::IPosition(3, 4, channelCount, b.rowCount));
                b.data = complex_t(0.0, 0.0);
            }
            else {
                dataColumn.getColumnRange(rows, b.data, true);
            }
            ioSeconds += seconds(t);
        };

        ProgressBar progress(taskDesc.str());
        auto writeBlock = [&](Block& b)
        {
            const clock::time_point t = clock::now();
            const casacore::Slicer rows(casacore::IPosition(1, b.startRow), casacore::IPosition(1, b.rowCount));
            dataColumn.putColumnRange(rows, b.data);
            ioSeconds += seconds(t);
            progress.SetProgress(b.startRow + b.rowCount, nRow);
        };

        // Predict row i of a block, if it is a cross-correlation, and combine
        // it with the block's data, with the same arithmetic as the
        // row-by-row version this replaced (noise, if any, is added afterwards)
        auto predictRow = [&](Block& b, size_t i, std::complex<double>* modelData)
        {
            const size_t a1 = b.antenna1[i], a2 = b.antenna2[i];
            if(a1 == a2)
                return;
            const double* uvw = b.uvw.data() + 3*i;
            for(size_t ch=0; ch!=channelCount; ++ch)
            {
                const double lambda = wavelengths[ch];
                predicter.Predict4(modelData + 4*ch, model, uvw[0]/lambda, uvw[1]/lambda, uvw[2]/lambda, ch, a1, a2);
            }
            complex_t* dataPtr = b.data.data() + valuesPerRow*i;
            for(size_t v=0; v!=valuesPerRow; ++v)
            {
                const std::complex<double> predicted = modelData[v];
                switch(_cmode)
                {
                    case 's': dataPtr[v] -= predicted; break;
                    case 'a': dataPtr[v] += predicted; break;
                    case 'c': dataPtr[v] = predicted; break;
                    case 'z': dataPtr[v] -= dataPtr[v]; break;
                }
            }
        };
        std::atomic<size_t> nextRow(0);
        auto predictBlock = [&](Block& b, boost::thread_group& workers)
        {
            nextRow = 0;
            Block* block = &b;
            for(size_t t=0; t!=_threadCount; ++t)
            {
                workers.create_thread([block, &predictRow, &nextRow, valuesPerRow]()
                {
                    std::vector<std::complex<double>> modelData(valuesPerRow);
                    for(size_t i = nextRow++; i < block->rowCount; i = nextRow++)
                        predictRow(*block, i, modelData.data());
                });
            }
        };

        // Predict block k while writing block k-1 and reading block k+1
        readBlock(blocks[0], 0);
        for(size_t k=0; k*blockRows < nRow; ++k)
        {
            Block& current = blocks[k % 2];
            Block& other = blocks[(k+1) % 2];
            boost::thread_group workers;
            try {
                predictBlock(current, workers);
                if(k != 0)
                    writeBlock(other);
                if((k+1)*blockRows < nRow)
                    readBlock(other, (k+1)*blockRows);
            } catch(...) {
                // The workers use this function's locals: let them finish
                // before the error propagates
                workers.join_all();
                throw;
            }
            const clock::time_point t = clock::now();
            workers.join_all();
            waitSeconds += seconds(t);
            if(_addNoise)
                addNoise(current);
            if((k+1)*blockRows >= nRow)
                writeBlock(current);
        }

        std::cout << "Processed " << nRow << " rows in " << seconds(startTime) << " s: "
            << ioSeconds << " s reading and writing the table, " << waitSeconds << " s waiting for predictions\n";
    }

private:
    struct Block
    {
        size_t startRow = 0, rowCount = 0;
        casacore::Vector<int> antenna1, antenna2;
        casacore::Array<double> uvw;
        casacore::Array<std::complex<float>> data;
    };

    /** Add noise to the predicted model of the cross-correlations of a block, in row order. */
    void addNoise(Block& b)
    {
        if(_cmode == 'z')
            return;
        const size_t valuesPerRow = b.data.shape()[0] * b.data.shape()[1];
        for(size_t i=0; i!=b.rowCount; ++i)
        {
            if(b.antenna1[i] == b.antenna2[i])
                continue;
            std::complex<float>* dataPtr = b.data.data() + valuesPerRow*i;
            for(size_t v=0; v!=valuesPerRow; ++v)
            {
                std::complex<double> noise(0.0, 0.0);
                addGausNoise(noise, _noiseSigma);
                if(_cmode == 's')
                    dataPtr[v] -= noise;
                else
                    dataPtr[v] += noise;
            }
        }
    }

    template<typename T>
    void addGausNoise(std::complex<T> &value, double sigma)
    {
        long double x1, x2, w;

        do {
            long double r1 = (long double) rand() / (long double) RAND_MAX;
            long double r2 = (long double) rand() / (long double) RAND_MAX;
            x1 = 2.0 * r1 - 1.0;
            x2 = 2.0 * r2 - 1.0;
            w = x1 * x1 + x2 * x2;
        } while ( w >= 1.0 );

        w = std::sqrt( (-2.0 * std::log( w ) ) / w ) * sigma;
        value += std::complex<T>(x1 * w, x2 * w);
    }

    bool _addNoise, _columnIsNew;
    char _cmode;
    double _noiseSigma;
    size_t _threadCount;
    std::string _dataColumn;
};

#endif
