// $Id$
//==============================================================================
//!
//! \file SIMSolver.h
//!
//! \date Oct 12 2012
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief SIM solver class template.
//!
//==============================================================================

#ifndef _SIM_SOLVER_H_
#define _SIM_SOLVER_H_

#include "IFEM.h"
#include "SIMadmin.h"
#include "TimeStep.h"
#include "HDF5Restart.h"
#include "HDF5Writer.h"
#include "tinyxml2.h"


/*!
  \brief Template class for stationary simulator drivers.
  \details This template can be instantiated over any type implementing the
  ISolver interface. It provides data output to HDF5 and VTF.
*/

template<class T1> class SIMSolverStat : public SIMadmin
{
public:
  //! \brief The constructor initializes the reference to the actual solver.
  explicit SIMSolverStat(T1& s1, const char* head = nullptr)
    : SIMadmin(head), S1(s1)
  {
    exporter = nullptr;
    startExpLevel = 0;
  }

  //! \brief The destructor deletes the results data exporter object.
  virtual ~SIMSolverStat() { delete exporter; }

  //! \brief Nothing to read for this template.
  virtual bool read(const char*) { return true; }

  //! \brief Handles application data output.
  //! \param[in] hdf5file The file to save to
  //! \param[in] modelAdm Process administrator to use
  //! \param[in] saveInterval The stride in the output file
  void handleDataOutput(const std::string& hdf5file,
                        const ProcessAdm& modelAdm,
                        int saveInterval = 1)
  {
    if (IFEM::getOptions().discretization == ASM::Spectral && !hdf5file.empty())
      IFEM::cout <<"\n  ** HDF5 output is not available for spectral"
                 <<" discretization. Deactivating...\n"<< std::endl;
    else
    {
      exporter = new DataExporter(true,saveInterval,startExpLevel);
      exporter->registerWriter(new HDF5Writer(hdf5file,modelAdm));
      S1.registerFields(*exporter);
      IFEM::registerCallback(*exporter);
    }
  }

protected:
  //! \brief Writes an application-specific heading, if provided
  void printHeading(const char* heading)
  {
    if (heading)
    {
      std::string myHeading(heading);
      size_t n = myHeading.find_last_of('\n');
      if (n+1 < myHeading.size()) n = myHeading.size()-n;
      IFEM::cout <<"\n\n"<< myHeading <<"\n";
      for (size_t i = 0; i < n && i < myHeading.size(); i++) IFEM::cout <<'=';
      IFEM::cout << std::endl;
    }
  }

public:
  //! \brief Solves the stationary problem.
  virtual int solveProblem(char* infile, const char* heading = nullptr)
  {
    // Save FE model to VTF for visualization
    int geoBlk = 0, nBlock = 0;
    if (!S1.saveModel(infile,geoBlk,nBlock))
      return 1;

    this->printHeading(heading);

    // Solve the stationary problem
    TimeStep dummy;
    if (!S1.solveStep(dummy))
      return 2;

    // Save the results
    if (!S1.saveStep(dummy,nBlock))
      return 4;

    if (exporter && !exporter->dumpTimeLevel())
      return 5;

    return 0;
  }

protected:
  T1& S1; //!< The actual solver

  DataExporter* exporter; //!< Administrator for result output to HDF5 file
  int      startExpLevel; //!< Initial time level for the DataExporter
};


/*!
  \brief Template class for transient simulator drivers.
  \details This template can be instantiated over any type implementing the
  ISolver interface. It provides a time stepping loop and restart in addition.
*/

template<class T1> class SIMSolver : public SIMSolverStat<T1>
{
public:
  //! \brief The constructor initializes the reference to the actual solver.
  explicit SIMSolver(T1& s1) : SIMSolverStat<T1>(s1,"Time integration driver")
  {
    saveDivergedSol = dumpLog = false;
    restartAdm = nullptr;
    restartProcAdm = nullptr;
    startRstLevel = 0;
  }

  //! \brief The destructor deletes the restart data handler.
  virtual ~SIMSolver() { delete restartAdm; delete restartProcAdm; }

  //! \brief Reads solver data from the specified input file.
  virtual bool read(const char* file) { return this->SIMadmin::read(file); }

  //! \brief Returns a const reference to the time stepping information.
  const TimeStep& getTimePrm() const { return tp; }

  //! \brief Overrides the stop time that was read from the input file.
  void setStopTime(double t) { tp.stopTime = t; }

  //! \brief Advances the time step one step forward.
  bool advanceStep() { return tp.increment() && this->S1.advanceStep(tp); }

  //! \brief Solves the problem up to the final time.
  virtual int solveProblem(char* infile, const char* heading = nullptr)
  {
    // Save FE model to VTF and HDF5 for visualization.
    // Save the initial configuration also if multi-step simulation.
    int geoBlk = 0, nBlock = 0;
    if (!this->saveState(geoBlk,nBlock,true,infile,tp.multiSteps()))
      return 2;

    this->printHeading(heading);

    // Lambda function saving current converged state for cutback.
    HDF5Restart::SerializeData state;
    auto saveCurrentState = [&state,&solver=this->S1]()
    {
      if (solver.serialize(state))
        return true;

#ifdef HAS_CEREAL
      IFEM::cout <<"\n  ** The solver state could not be saved,";
#else
      IFEM::cout <<"\n  ** This build has no serialization support (cereal),";
#endif
      IFEM::cout <<" cutback is deactivated."<< std::endl;
      return false;
    };

    // Check if cutback is enabled, and save the initial state if so
    bool cutback = tp.hasCutback() && saveCurrentState();

    // Solve for each time step up to final time
    while (this->advanceStep())
    {
      bool ok = this->S1.solveStep(tp);
      // Try to restart the time step with a smaller step size if it diverged
      while (!ok && cutback && tp.cutback())
        if (!this->S1.deSerialize(state))
        {
          std::cerr <<" *** SIMSolver: Could not restore the solver state"
                    <<" to cutback from."<< std::endl;
          return 3;
        }
        else if (!this->S1.advanceStep(tp))
        {
          std::cerr <<" *** SIMSolver: Could not advance from the restored"
                    <<" solver state."<< std::endl;
          return 3;
        }
        else
          ok = this->S1.solveStep(tp);

      if (!ok)
        return saveDivergedSol && !this->S1.saveStep(tp,nBlock) ? 4 : 3;
      else if (!this->saveState(geoBlk,nBlock))
        return 4;
      else
        IFEM::pollControllerFifo();

      if (cutback)
      {
        // Save the solver state to restart a diverging time step from
        state.clear();
        cutback = saveCurrentState();
      }
    }

    return 0;
  }

  //! \brief Handles application data output.
  //! \param[in] hdf5file The file to save to
  //! \param[in] modelAdm Process administrator to use
  //! \param[in] saveInterval The stride in the output file
  //! \param[in] restartInterval The stride in the restart file
  void handleDataOutput(const std::string& hdf5file,
                        const ProcessAdm& modelAdm,
                        int saveInterval = 1,
                        int restartInterval = 0)
  {
    this->SIMSolverStat<T1>::handleDataOutput(hdf5file, modelAdm, saveInterval);
    if (restartInterval < 1) return; // No restart output

    const ProcessAdm* adm = nullptr;
    if (!modelAdm.dd.isPartitioned())
      adm = &modelAdm;
    else if (modelAdm.getProcId() == 0)
      adm = restartProcAdm = new ProcessAdm();
    else
      return; // Restart output on processor 0 only

    restartAdm = new HDF5Restart(hdf5file+"_restart", *adm, restartInterval,
                                 startRstLevel, tp.step);
  }

  //! \brief Serialize internal state for restarting purposes.
  //! \param data Container for serialized data
  virtual bool serialize(HDF5Restart::SerializeData& data)
  {
    return tp.serialize(data) && this->S1.serialize(data);
  }

  //! \brief Set internal state from a serialized state.
  //! \param[in] data Container for serialized data
  virtual bool deSerialize(const HDF5Restart::SerializeData& data)
  {
    return tp.deSerialize(data) && this->S1.deSerialize(data);
  }

protected:
  //! \brief Parses a data section from an input stream.
  virtual bool parse(char* keyw, std::istream& is) { return tp.parse(keyw,is); }

  //! \brief Parses a data section from an XML element.
  virtual bool parse(const tinyxml2::XMLElement* elem)
  {
    if (strcasecmp(elem->Value(),"postprocessing"))
      return tp.parse(elem);

    const tinyxml2::XMLElement* child = elem->FirstChildElement();
    for (; child; child = child->NextSiblingElement())
      if (!strncasecmp(child->Value(),"savediverg",10))
        saveDivergedSol = true;
      else if (!strncasecmp(child->Value(),"dumplog",7))
        dumpLog = true;

    return true;
  }

  //! \brief Saves geometry and results to VTF and HDF5 for current time step.
  bool saveState(int& geoBlk, int& nBlock, bool newMesh = false,
                 char* infile = nullptr, bool saveRes = true)
  {
    if (newMesh && !this->S1.saveModel(infile,geoBlk,nBlock))
      return false; // saving new geometry to VTF failed
    else if (!saveRes)
      return true;  // no result saving
    else if (!this->S1.saveStep(tp,nBlock))
      return false; // saving results to VTF failed

    DataExporter* exportAdm = SIMSolverStat<T1>::exporter;
    if (exportAdm && !exportAdm->dumpTimeLevel(&tp,newMesh,dumpLog))
      return false; // saving results to HDF5 failed

    if (!restartAdm || !restartAdm->dumpStep(tp))
      return true;  // no restart output for this step

    if (dumpLog)
      IFEM::cout <<"  Serializing simulator state for restart (time level "
                 << restartAdm->getTimeLevel()+1 <<")"<< std::endl;

    HDF5Restart::SerializeData data;
    if (exportAdm)
      data["TimeLevel"] = std::to_string(exportAdm->getTimeLevel());
    return this->serialize(data) ? restartAdm->writeData(data) : true;
  }

public:
  //! \brief Handles application restarts by reading a serialized solver state.
  //! \param[in] restartFile File to read restart state from
  //! \param[in] restartStep Index of the time level to read restart state for
  //! \return One-based time level index of the restart state read.
  //! If zero, no restart specified. If negative, read failure.
  int restart(const std::string& restartFile, int restartStep)
  {
    if (restartFile.empty()) return 0;

    ProcessAdm oneAdm;
    const ProcessAdm& adm = this->S1.getProcessAdm();
    HDF5Restart hdf(restartFile, adm.dd.isPartitioned() ? oneAdm : adm);

    HDF5Restart::SerializeData data;
    if ((restartStep = hdf.readData(data,restartStep-1)) >= 0)
    {
      IFEM::cout <<"\n === Restarting from a serialized state ==="
                 <<"\n     file = "<< restartFile
                 <<"\n     step = "<< restartStep+1;
      if (this->deSerialize(data))
      {
        // Record time levels in case we are saving results in the restart also
        startRstLevel = restartStep;
        HDF5Restart::SerializeData::const_iterator it = data.find("TimeLevel");
        if (it != data.end())
        {
          SIMSolverStat<T1>::startExpLevel = atoi(it->second.c_str());
          IFEM::cout <<" "<< SIMSolverStat<T1>::startExpLevel+1;
        }
        else
          SIMSolverStat<T1>::startExpLevel = startRstLevel;
      }
      else
        restartStep = -2;
      IFEM::cout << std::endl;
    }

    if (restartStep < 0)
      std::cerr <<" *** SIMSolver: Failed to read restart data."<< std::endl;
    return restartStep;
  }

private:
  bool saveDivergedSol; //!< If \e true, save also the diverged solution to VTF

protected:
  bool dumpLog; //!< Set to \e true, to print out dump time levels
  TimeStep tp;  //!< Time stepping information
  HDF5Restart*    restartAdm; //!< Administrator for restart output
  ProcessAdm* restartProcAdm; //!< Process admin used for restart output
  int          startRstLevel; //!< Initial time level for the restart output
};

#endif
