// $Id$
//==============================================================================
//!
//! \file SIMinput.C
//!
//! \date Sep 24 2016
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Sub-class with functionality for model input and setup.
//!
//==============================================================================

#include "SIMinput.h"
#include "SIMoptions.h"
#include "ModelGenerator.h"
#include "ASMbase.h"
#include "Integrand.h"
#include "ASMunstruct.h"
#ifdef HAS_LRSPLINE
#include "LR/ASMLRSpline.h"
#endif
#include "IntegrandBase.h"
#include "GlbL2projector.h"
#include "LinSolParams.h"
#include "DualField.h"
#include "Functions.h"
#include "FunctionSum.h"
#include "Utilities.h"
#include "Vec3Oper.h"
#include "HDF5Reader.h"
#include "HDF5Restart.h"
#include "IFEM.h"
#include "tinyxml2.h"
#include <algorithm>
#include <fstream>
#include <sstream>
#include <numeric>


SIMinput::SIMinput (IntegrandBase* itg) : SIMbase(itg)
{
  myGen = nullptr;
  isReading = isSaved = false;
}


std::istream* SIMinput::getPatchStream (const char* tag, const char* patch)
{
  if (!strcasecmp(tag+5,"file"))
  {
    IFEM::cout <<"\tReading data file "<< patch << std::endl;
    return new std::ifstream(patch);
  }
  else if (!strcasecmp(tag+5,"es") || strlen(tag) == 5)
  {
    IFEM::cout <<"\tReading inlined patch geometry definition"<< std::endl;
    // Replace all '\' and '|' characters in the string by newline '\n'
    for (size_t i = 0; i < strlen(patch); i++)
      if (patch[i] == '\\' || patch[i] == '|')
        const_cast<char&>(patch[i]) = '\n';
    return new std::stringstream(patch);
  }
  else
    return nullptr;
}


bool SIMinput::readPatches (std::istream& isp, const char* whiteSpace)
{
  unsigned short int maxSpaceDim = 0;
  for (int pchInd = myModel.size(); isp.good(); pchInd++)
    if (ASMbase* pch = this->readPatch(isp,pchInd,CharVec(),whiteSpace); pch)
    {
      myModel.push_back(pch);
      if (pch->getNoSpaceDim() > maxSpaceDim)
        maxSpaceDim = pch->getNoSpaceDim();
    }
    else if (this->getLocalPatchIndex(pchInd+1) > 0)
      return false;

  // Reset number of space dimensions if all patches have less than nsd
  if (maxSpaceDim > 0 && maxSpaceDim < nsd)
  {
    IFEM::cout <<"  Resetting number of space dimensions to "<< maxSpaceDim
               <<" to match patch file dimensionality."<< std::endl;
    nsd = maxSpaceDim;
  }

  return true;
}


bool SIMinput::addInterfaceElms ()
{
  myIfcElms.clear();

  int nextId = 0;
  for (const ASMbase* pch : myModel)
    for (size_t e = 1; e <= pch->getNoElms(true); e++)
      nextId = std::max(nextId,abs(pch->getElmID(e)));

  size_t nifc = 0;
  for (const ASM::Interface& ifc : myInterfaces)
  {
    if (ifc.dim + 1 != static_cast<int>(this->getNoParamDim()))
      continue; // not a face of the model

    const int mp = this->getLocalPatchIndex(ifc.master);
    const int sp = this->getLocalPatchIndex(ifc.slave);
    if (mp < 1 || sp < 1)
    {
      std::cerr <<" *** SIMinput::addInterfaceElms: The interface between"
                <<" patches "<< ifc.master <<" and "<< ifc.slave
                <<"\n     has only one side on this process, which a term"
                <<" spanning it cannot be integrated from."<< std::endl;
      return false;
    }

    ASMbase* mpch = myModel[mp-1];
    const ASMbase* spch = myModel[sp-1];

    IntVec melms, selms;
    mpch->getBoundaryElms(ifc.midx,melms,0,true);
    spch->getBoundaryElms(ifc.sidx,selms,0,true);
    if (melms.size() != selms.size())
    {
      std::cerr <<" *** SIMinput::addInterfaceElms: The interface between"
                <<" patches "<< ifc.master <<" and "<< ifc.slave <<" has "
                << melms.size() <<" and "<< selms.size()
                <<"\n     elements on its two sides. They have to match."
                << std::endl;
      return false;
    }

    size_t m1 = 0, m2 = 0, s1 = 0, s2 = 0;
    if (!mpch->getBoundaryElmSize(ifc.midx,m1,m2) ||
        !spch->getBoundaryElmSize(ifc.sidx,s1,s2) ||
        m1*m2 != melms.size() || s1*s2 != selms.size())
    {
      std::cerr <<" *** SIMinput::addInterfaceElms: Boundary "<< ifc.midx
                <<" of patch "<< ifc.master <<" and boundary "<< ifc.sidx
                <<"\n     of patch "<< ifc.slave <<" do not say how their"
                <<" elements are laid out."<< std::endl;
      return false;
    }

    /*
      Lambda function mapping grid locations of an interface onto opposite side.
      i = Index along its first direction, counted from zero
      j = Index along its second direction (for 3D only)
      n1, n2 = Number of places along first and second direction, respectively
      The indices of the point on the other side of the interface are returned.

      The grids of the two sides are the same grid counted in two ways. The
      orientation flag says how: For faces, its lowest two bits reverse each of
      the directions, and the third says the two sides count them the other way
      around. For edges it says whether the two run along in opposite direction.
    */
    auto facingIndex = [&ifc](size_t i, size_t j, size_t n1, size_t n2)
    {
      if (ifc.dim < 2)
        return std::make_pair(ifc.orient ? n1-1-i : i,
                              static_cast<size_t>(0));

      if (ifc.orient & 4)
      {
        std::swap(i,j);
        std::swap(n1,n2);
      }

      return std::make_pair((ifc.orient & 2) ? n1-1-i : i,
                            (ifc.orient & 1) ? n2-1-j : j);
    };

    // Put the far side in the order of the near one, so that what is walked
    // when the term is integrated is pairs
    IntVec facing;
    facing.reserve(melms.size());
    for (size_t j = 0; j < m2; j++)
      for (size_t i = 0; i < m1; i++)
      {
        size_t k, l;
        std::tie(k,l) = facingIndex(i,j,m1,m2);
        if (k >= s1 || l >= s2)
        {
          std::cerr <<" *** SIMinput::addInterfaceElms: The interface between"
                    <<" patches "<< ifc.master <<" and "<< ifc.slave
                    <<"\n     is "<< m1 <<" by "<< m2 <<" elements on one side"
                    <<" and "<< s1 <<" by "<< s2 <<" on the other side,"
                    <<"\n     which its orientation "<< ifc.orient
                    <<" cannot pair."<< std::endl;
          return false;
        }
        facing.push_back(selms[l*s1+k]);
      }

    selms.swap(facing);

    std::vector<IntVec> xnodes;
    std::vector<std::vector<size_t>> sizes;
    xnodes.reserve(selms.size());
    sizes.reserve(selms.size());
    for (int sel : selms)
    {
      IntVec global;
      for (int inod : spch->getElementNodes(sel+1))
        global.push_back(spch->getNodeID(inod+1));
      xnodes.push_back(global);
      sizes.push_back(spch->getElementSizes(sel+1));
    }

    InterfaceElms built;
    built.master = mp;
    built.slave  = sp;
    built.midx   = ifc.midx;
    built.sidx   = ifc.sidx;
    built.orient = ifc.orient;
    built.melms  = melms;
    built.selms  = selms;
    built.first  = mpch->getNoElms(true,true); // they are appended after these

    if (!mpch->addInterfaceElms(ifc.midx,xnodes,sizes,nextId))
      return false;

    myIfcElms.push_back(built);
    ++nifc;
  }

  if (nifc > 0)
    IFEM::cout <<"\nAdded elements over "<< nifc <<" patch interfaces"
               << std::endl;

  return true;
}


bool SIMinput::parseGeometryTag (const tinyxml2::XMLElement* elem)
{
  IFEM::cout <<"  Parsing <"<< elem->Value() <<">"<< std::endl;

  if (!strncasecmp(elem->Value(),"patch",5) && elem->FirstChild())
  {
    if (!myModel.empty() && !isReading)
      return true; // We already have a model, skip geometry definition

    const char* patch = elem->FirstChild()->Value();
    std::istream* isp = getPatchStream(elem->Value(),patch);
    if (!isp) return true; // Neither <patch>, <patches> nor <patchfile>

    size_t oldPatches = myModel.size();
    this->readPatches(*isp,"\t");
    delete isp;

    if (myModel.size() == oldPatches)
    {
      std::cerr <<" *** SIMinput::parse: No patches read."<< std::endl;
      return false;
    }

    std::string fileNum;
    utl::getAttribute(elem,"num",fileNum,true);
    if (fileNum == "first" || fileNum == "1")
      isReading = true;
    else if (fileNum == "last")
      isReading = false;

    if (myPatches.empty() && !isReading)
      nGlPatches = myModel.size();
  }

  else if (!strcasecmp(elem->Value(),"nodefile") && elem->FirstChild())
  {
    if (!this->createFEMmodel())
      return false;

    const char* file = elem->FirstChild()->Value();
    if (strstr(file,".gno"))
    {
      std::ifstream isn(file);
      if (!isn.good())
      {
        std::cerr <<" *** SIMinput::parse: Failure opening input file \""
                  << file <<"\"."<< std::endl;
        return false;
      }

      IFEM::cout <<"\tReading data file "<< file << std::endl;
      this->readNodes(isn);
    }
    else if (strstr(file,".hdf5"))
    {
      IFEM::cout <<"\tReading global node numbers from "<< file << std::endl;
      ProcessAdm dummyAdm;
      HDF5Reader hdf5(file,dummyAdm);
      const char* fld = elem->Attribute("field");
      std::string grp = "/0/" + std::string(fld ? fld : "node numbers") + "/";
      for (int i = 1; i <= nGlPatches; i++)
        if (ASMbase* pch = this->getPatch(i,true); pch)
          if (IntVec nodes; hdf5.readVector(grp + std::to_string(i),nodes))
            pch->setNodeNumbers(nodes);
    }
  }

  else if (!strcasecmp(elem->Value(),"partitioning"))
  {
    int proc = 0;
    if (!utl::getAttribute(elem,"procs",proc))
      return false;
    else if (proc != adm.getNoProcs()) // silently ignore
      return true;
    IFEM::cout <<"\tNumber of partitions: "<< proc << std::endl;

    const tinyxml2::XMLElement* part = elem->FirstChildElement("part");
    if (part) nGlPatches = 0;
    for (; part; part = part->NextSiblingElement("part"))
    {
      int first = -2, last = -2;
      utl::getAttribute(part,"proc",proc);
      utl::getAttribute(part,"lower",first);
      utl::getAttribute(part,"upper",last);

      if (last > nGlPatches)
        nGlPatches = last;

      if (proc == adm.getProcId() && first >= 0)
      {
        myPatches.resize(last-first+1);
        std::iota(myPatches.begin(),myPatches.end(),first);
      }
      for (int i = first; i <= last; i++)
        adm.dd.setPatchOwner(i,proc);
    }

    // If equal number of blocks per processor
    if (myPatches.empty() && utl::getAttribute(elem,"nperproc",proc))
    {
      myPatches.resize(proc);
      std::iota(myPatches.begin(),myPatches.end(),adm.getProcId()*proc+1);
      nGlPatches = adm.getNoProcs()*proc;
      for (int i = 1; i <= nGlPatches; i++)
        adm.dd.setPatchOwner(i,(i-1)/proc);
    }

    std::string file;
    if (myPatches.empty() && utl::getAttribute(elem,"file",file))
    {
      IntVec elms;
      std::ifstream ifs(file, std::ios_base::in | std::ios_base::binary);
      if (ifs.good())
      {
        IFEM::cout <<"\tReading partitioning from file "<< file;

        IntVec elmOfs(adm.getNoProcs());
        int procId = 0;
        size_t ofs = 0;
        for (int& eofs : elmOfs)
        {
          ifs.read(reinterpret_cast<char*>(&eofs), sizeof(int));
          if (procId++ < adm.getProcId()) ofs += eofs;
        }
        ifs.seekg(ofs*sizeof(int), std::ios_base::cur);
        elms.resize(elmOfs[adm.getProcId()]);
        for (int& eofs : elmOfs)
          ifs.read(reinterpret_cast<char*>(&eofs), sizeof(int));

        IFEM::cout <<", size = "<< elms.size() << std::endl;
      }
      bool save = false;
      utl::getAttribute(elem,"save",save);
      adm.dd.setElms(elms, save ? file : "");
    }
  }

  else if (!strcasecmp(elem->Value(),"topologysets"))
  {
    std::string name;
    const tinyxml2::XMLElement* set = elem->FirstChildElement("set");
    for (; set; set = set->NextSiblingElement("set"))
      if (utl::getAttribute(set,"name",name))
      {
        std::string type;
        int idim = 3;
        utl::getAttribute(set,"type",type,true);
        bool nodes0 = type == "nodes0";
        if (type == "volume")
          idim = 3;
        else if (type == "face" || type == "surface")
          idim = 2;
        else if (type == "edge" || type == "curve")
          idim = 1;
        else if (type == "vertex" || type == "point")
          idim = 0;
        else if (type == "nodes" || nodes0)
          idim = 4;
        else if (type == "elements")
          idim = 5;
        else if (type == "bbox")
          idim = 6;
        else
          utl::getAttribute(set,"dimension",idim);
        short int closure = ASM::CLOSED;
        if (idim > 0 && idim < static_cast<int>(this->getNoParamDim()) &&
            utl::getAttribute(set,"closure",type,true))
        {
          std::istringstream words(type);
          std::vector<short int> sides;
          for (std::string word; words >> word;)
            if (word == "closed")
              sides.push_back(ASM::CLOSED);
            else if (word == "open")
              sides.push_back(ASM::OPEN);
            else if (word == "start")
              sides.push_back(ASM::OPEN_START);
            else if (word == "end")
              sides.push_back(ASM::OPEN_END);
            else
            {
              std::cerr <<" *** SIMinput::parse: Invalid closure \""<< word <<"\".\n"
                        <<"     Should be one of \"closed\", \"open\", \"start\", \"end\"."
                        << std::endl;
              return false;
            }

          if (sides.size() == 1)
            sides.resize(idim,sides.front()); // one word covers them all
          else
            sides.resize(idim,ASM::CLOSED);   // the rest closed, extra ignored

          for (int d = 0; d < idim; d++)
            closure |= sides[d] << 2*d;

          if (closure == ASM::wholeBoundary(idim))
            idim = -idim; // as it has always been written, for the whole item
        }

        TopEntity& top = myEntitys[name];
        const tinyxml2::XMLElement* item = set->FirstChildElement("item");
        for (; item; item = item->NextSiblingElement("item"))
        {
          const tinyxml2::XMLNode* child = item->FirstChild();

          IntVec patches;
          this->parsePatchList(item,patches);
          for (int patch : patches)
            if (int pid = this->getLocalPatchIndex(patch); pid > 0)
            {
              int setIndex = 0;
              ASMbase* pch = myModel[pid-1];
              if (abs(idim) == (int)this->getNoParamDim())
                top.emplace(pid,0,idim);
              else if (idim == 4)
              {
                if (!child)
                  setIndex = pch->getNodeSetIdx(name);
                else
                  setIndex = pch->parseNodeSet(name,child->Value(),nodes0);
                if (setIndex > 0)
                  top.emplace(pid,setIndex,idim);
              }
              else if (idim == 5)
              {
                if (!child)
                  setIndex = pch->getElementSetIdx(name);
                else if (utl::getAttribute(item,"type",type) && type == "bbox")
                {
                  std::string unionSet;
                  utl::getAttribute(item,"union",unionSet);
                  setIndex = pch->parseElemBox(name,unionSet,child->Value());
                }
                else
                  setIndex = pch->parseElemSet(name,child->Value());
                if (setIndex > 0)
                  top.emplace(pid,setIndex,idim);
              }
              else if (idim == 6 && child)
              {
                setIndex = pch->parseNodeBox(name,child->Value());
                if (setIndex > 0)
                  top.emplace(pid,setIndex,4);
              }
              else if (child)
              {
                IntVec items;
                utl::parseIntegers(items,child->Value());
                for (int item : items)
                {
                  const TopItem it(pid,item,idim,closure);
                  top.erase(it);
                  top.insert(it);
                }
              }
            }
        }

        item = set->FirstChildElement("point");
        for (; idim == 0 && item; item = item->NextSiblingElement("point"))
          if (item->FirstChild() && item->FirstChild()->Value())
          {
            std::stringstream value(item->FirstChild()->Value());
            Vec3 Xpt;
            value >> Xpt;
            top.emplace(0,myTopPts.size());
            myTopPts.emplace_back(0,Xpt);
          }
      }

    if (!myEntitys.empty())
    {
      IFEM::cout <<"\tTopology sets: ";
      TopologySet::const_iterator it;
      for (it = myEntitys.begin(); it != myEntitys.end(); ++it)
      {
        if (it != myEntitys.begin())
          IFEM::cout <<"\t               ";
        IFEM::cout << it->first;
        for (const TopItem& ti : it->second)
        {
          IFEM::cout << ti;
          if (ti.patch == 0 && ti.item >= 0 && ti.item < (int)myTopPts.size())
            IFEM::cout <<" "<< myTopPts[ti.item].second;
        }
        IFEM::cout << std::endl;
      }
    }
  }

  else if (!strcasecmp(elem->Value(),"activation") && elem->FirstChild())
  {
    int patch = 0;
    std::string type("expression");
    utl::getAttribute(elem,"patch",patch);
    utl::getAttribute(elem,"type",type,true);
    if (patch < 1 || patch > nGlPatches)
    {
      std::cerr <<" *** SIMinput::parse: Invalid patch index "
                << patch <<"."<< std::endl;
      return false;
    }
    if (ASMbase* pch = this->getPatch(patch,true); pch)
    {
      const char* funcdef = elem->FirstChild()->Value();
      IFEM::cout <<"\tActivation function for P"<< patch
                 <<": "<< funcdef << std::endl;
      pch->setElementActivator(this->parseElemActivator(funcdef,type));
    }
  }

  return true;
}


/*!
  This method can not be part of the SIMinput::parseGeometryTag() method,
  since the periodicities must be processed after the patches have been
  order-elevated and/or refined. The method is instead invoked from the
  dimension-specific sub-classes which handle the refinements.
*/

bool SIMinput::parsePeriodic (const tinyxml2::XMLElement* elem)
{
  if (strcasecmp(elem->Value(),"periodic") || !this->createFEMmodel())
    return false;

  int perdir = 1;
  IntVec patches;
  utl::getAttribute(elem,"dir",perdir);
  this->parsePatchList(elem,patches);
  for (int patch : patches)
    if (ASMbase* pch = this->getPatch(patch,true); pch)
    {
      IFEM::cout <<"\tPeriodic "<< char('H'+perdir) <<"-direction P"<< patch
                 << std::endl;
      pch->closeBoundaries(perdir);
    }

  return !patches.empty();
}


//! \brief Integer value flagging global axes in boundary conditions.
#define GLOBAL_AXES     -1
//! \brief Integer value flagging local axes in boundary conditions.
#define LOCAL_AXES      -2
//! \brief Integer value flagging local projected axes in boundary conditions.
#define LOCAL_PROJECTED -3

bool SIMinput::parseBCTag (const tinyxml2::XMLElement* elem)
{
  IFEM::cout <<"  Parsing <"<< elem->Value() <<">"<< std::endl;

  // Lambda function returning the first text value of the XML tag.
  auto getTextValue = [elem]() -> const char*
  {
    for (const tinyxml2::XMLNode* child = elem->FirstChild();
         child; child = child->NextSibling())
      if (child->ToText()) // ignore potential XML comments
        return child->Value();
    return nullptr;
  };

  if (!strcasecmp(elem->Value(),"propertyfile") && elem->FirstChild())
  {
    const char* file = elem->FirstChild()->Value();
    std::ifstream isp(file);
    if (!isp)
    {
      std::cerr <<" *** SIMinput::parseBCTag: Failure opening input file \""
                << file <<"\"."<< std::endl;
      return false;
    }
    IFEM::cout <<"\tReading data file "<< file << std::endl;
    while (isp.good())
    {
      Property p;
      int ldim, lindex = 0;
      isp >> p.pindx >> p.patch >> ldim;
      if (ldim < (int)this->getNoParamDim())
        isp >> lindex;

      // We always require the item indices to be 1-based
      p.ldim = ldim;
      p.lindx = 1+lindex;
      p.patch = this->getLocalPatchIndex(1+p.patch);
      if (p.patch > 0 && isp.good())
        myProps.push_back(p);
    }
  }

  else if (!strcasecmp(elem->Value(),"propertycodes"))

    for (const tinyxml2::XMLElement* code = elem->FirstChildElement("code");
         code; code = code->NextSiblingElement("code"))
    {
      int icode = 0;
      utl::getAttribute(code,"value",icode);
      for (const tinyxml2::XMLElement* patch = code->FirstChildElement("patch");
           patch; patch = patch->NextSiblingElement("patch"))
      {
        Property p;
        int ival = 0;
        p.pindx = icode;
        if (utl::getAttribute(patch,"face",ival))
          p.ldim = 2;
        else if (utl::getAttribute(patch,"edge",ival))
          p.ldim = 1;
        else if (utl::getAttribute(patch,"vertex",ival))
          p.ldim = 0;
        if (ival > 0)
          p.lindx = ival;
        if (utl::getAttribute(patch,"index",ival) && ival > 0)
          if (p.lindx > 0 && (p.patch = this->getLocalPatchIndex(ival)) > 0)
            myProps.push_back(p);
      }
    }

  else if (!strcasecmp(elem->Value(),"neumann"))
  {
    std::string set, type;
    utl::getAttribute(elem,"set",set);
    utl::getAttribute(elem,"type",type,true);

    int ndir = 0, order = 1;
    utl::getAttribute(elem,"direction",ndir);
    utl::getAttribute(elem,"order",order);

    size_t i = myProps.size();
    int code = this->getUniquePropertyCode(set);
    if (code == 0) utl::getAttribute(elem,"code",code);
    IFEM::cout <<"\tNeumann code "<< code;

    if (order > 1)
    {
      IFEM::cout <<" order "<< order;
      // Flag Neumann order by increasing the topology index by 10
      for (; i < myProps.size(); i++)
        // But not for edge boundaries in 3D
        if (ASMbase* pch = this->getPatch(myProps[i].patch); pch)
          if (myProps[i].ldim+1 == pch->getNoParamDim())
            myProps[i].lindx += 10*(order-1);
    }

    if (type == "anasol")
    {
      IFEM::cout <<" (analytic)";
      this->setPropertyType(code,Property::NEUMANN_ANASOL);
    }
    else if (type == "generic")
    {
      IFEM::cout <<" (generic)";
      this->setPropertyType(code,Property::NEUMANN_GENERIC);
    }
    else if (type == "distributed")
    {
      IFEM::cout <<" (distributed force)";
      if (TractionFunc* f = utl::parseTracFunc(elem); f)
        myTracs[code] = f;
      else
        return false;
      this->setPropertyType(code,Property::NEUMANN);
    }
    else if (const char* nval = getTextValue(); nval)
    {
      IFEM::cout <<" direction "<< ndir;
      if (!type.empty())
        IFEM::cout <<" ("<< type <<")";
      this->setNeumann(nval,type,ndir,code);
    }
    else
      this->setPropertyType(code,Property::NEUMANN_GENERIC);

    IFEM::cout << std::endl;
  }

  else if (!strcasecmp(elem->Value(),"dirichlet") && !ignoreDirichlet)
  {
    const char* dval = nullptr;
    int comp = 0, symm = 0, basis = 1, direction = -1;
    bool override = false, autodiff = false;
    std::string set, type, axes;
    utl::getAttribute(elem,"set",set);
    utl::getAttribute(elem,"type",type,true);
    utl::getAttribute(elem,"basis",basis);
    // Handle predefined property codes for symmetry-conditions (C1-patches)
    if (type == "symmxy" || type == "symmyx")
      comp = symm = 12000;
    else if (type == "symmyz" || type == "symmzy")
      comp = symm = 23000;
    else if (type == "symmzx" || type == "symmxz")
      comp = symm = 31000;
    else if (type == "clamped")
      comp = 123123;
    else
    {
      dval = getTextValue();
      utl::getAttribute(elem,"override",override);
      utl::getAttribute(elem,"autodiff",autodiff);
      utl::getAttribute(elem,"axes",axes,true);
      utl::getAttribute(elem,"component",comp);
      utl::getAttribute(elem,"comp",comp);
      // As for tractions, direction 0 denotes the normal direction.
      // For a div-compatible basis the normal component is carried by one basis
      // alone, namely the one whose parameter is constant on the boundary,
      // so which basis that is depends on the boundary itself.
      // Flag it with a negative basis index and let setPropertyType()
      // resolve it for each boundary the property set expands into.
      if (utl::getAttribute(elem,"direction",direction) && direction == 0)
      {
        basis = Property::NORMAL_BASIS;
        comp = 1; // a div-compatible velocity basis has a single component
      }
    }
    const int bcComp = comp;
    int code = this->getUniquePropertyCode(set,comp);
    if (code == 0) utl::getAttribute(elem,"code",code);
    if (axes == "local projected")
      comp = LOCAL_PROJECTED;
    else if (axes == "local")
      comp = LOCAL_AXES;
    else
      comp = GLOBAL_AXES;
    if (comp <= LOCAL_AXES)
    {
      // Check for definition of first tangent direction (relevant for 3D only)
      utl::getAttribute(elem,"t1",axes,true);
      if (axes[0] >= 'x' && axes[0] <= 'z')
        comp -= 10*(axes[0]-'w');
    }

    IFEM::cout <<"\tDirichlet code "<< code;
    if (type == "anasol")
    {
      // Inhomogeneous Dirichlet condition derived from analytical solution
      IFEM::cout <<": (analytic)";
      this->setPropertyType(code,Property::DIRICHLET_ANASOL,-1,basis);
    }
    else if (!dval || strcmp(dval,"0.0") == 0 || strcmp(dval,"0") == 0)
    {
      // Homogeneous Dirichlet condition
      IFEM::cout <<": (fixed)";
      this->setPropertyType(code,Property::DIRICHLET,comp,basis);
      if (symm)
      {
        code = this->getUniquePropertyCode(set,1+(1+symm/10000)%3);
        IFEM::cout <<"\n\tDirichlet code "<< code <<": (fixed)";
        this->setPropertyType(code,Property::DIRICHLET,comp,basis);
      }
    }
    else
    {
      // Inhomogeneous Dirichlet condition imposed through constraint equations
      if (!type.empty())
        IFEM::cout <<" ("<< type <<")";
      if (override)
        this->setPropertyType(code,Property::DIRICHLET_OVERRIDE,comp,basis);
      else
        this->setPropertyType(code,Property::DIRICHLET_INHOM,comp,basis);

      if (type == "expression" && std::abs(bcComp) > 9)
      {
        // Multi-DOF Dirichlet expressions may define one expression per
        // constrained component, so parse as a vector function in that case
        if (VecFunc* f = utl::parseVecFunc(dval,type,"",autodiff); f)
          myVectors[abs(code)] = f;
        else
          return false;
      }
      else if (RealFunc* f = utl::parseRealFunc(dval,type,true,autodiff); f)
        myScalars[abs(code)] = f;
      else
        return false;
    }

    IFEM::cout << std::endl;
  }

  else if (!strcasecmp(elem->Value(),"robin"))
  {
    std::string set, type;
    utl::getAttribute(elem,"set",set);
    utl::getAttribute(elem,"type",type,true);
    int direction = 0;
    if (!utl::getAttribute(elem,"direction",direction))
      direction = 1 - this->getNoFields();

    int code = this->getUniquePropertyCode(set);
    if (code == 0) utl::getAttribute(elem,"code",code);

    IFEM::cout <<"\tRobin code "<< code;
    if (type == "anasol")
    {
      IFEM::cout <<" (analytic)";
      this->setPropertyType(code,Property::ROBIN_ANASOL);
    }
    else
    {
      if (!type.empty())
        IFEM::cout <<" ("<< type <<")";
      this->setPropertyType(code,Property::ROBIN);
      if (const char* rval = getTextValue(); rval)
        this->setNeumann(rval,type,direction,code);
    }

    IFEM::cout << std::endl;
  }

  return true;
}


bool SIMinput::parseICTag (const tinyxml2::XMLElement* elem)
{
  std::string field;
  if (!utl::getAttribute(elem,"field",field))
    return false;

  ICInfo info(field);
  std::string type("file"), file("nofile");
  utl::getAttribute(elem,"type",type);
  if (type == "file")
  {
    if (!utl::getAttribute(elem,"file",file) && elem->FirstChild())
      file = elem->FirstChild()->Value();
    utl::getAttribute(elem,"file_field",info.file_field);
    utl::getAttribute(elem,"file_level",info.file_level);
    utl::getAttribute(elem,"file_basis",info.file_basis);
    utl::getAttribute(elem,"geo_level",info.geo_level);
    utl::getAttribute(elem,"component",info.component);
    utl::getAttribute(elem,"comp",info.component);
  }
  else if (elem->FirstChild()) // function
  {
    info.function = elem->FirstChild()->Value();
    info.file_field = type;
    utl::getAttribute(elem,"component",info.component);
    utl::getAttribute(elem,"comp",info.component);
  }

  int sim_level = -1;
  if (utl::getAttribute(elem,"level",sim_level) && sim_level > -1)
    info.sim_field += '1'+char(sim_level);

  utl::getAttribute(elem,"basis",info.basis);
  myICs[file].push_back(info);

  IFEM::cout <<"\tInitial condition";
  if (type == "file")
    IFEM::cout <<" file: "<< file;
  else
    IFEM::cout <<" "<< type <<" function: "<< info.function;

  IFEM::cout <<"\n\tField name: \""<< info.sim_field <<"\"";
  if (info.basis > 0)
    IFEM::cout <<" on basis "<< (int)info.basis;
  if (type == "file")
    IFEM::cout <<" (on file \""<< info.file_field
               <<"\" at time level "<< info.geo_level <<")";
  else
    IFEM::cout <<" (component "<< (int)info.component <<")";

  if (sim_level > -1 || type == "file")
    IFEM::cout <<"\n\tTime level: "<< sim_level;
  if (type == "file")
    IFEM::cout <<" (on file "<< info.file_level <<")";

  IFEM::cout << std::endl;
  return true;
}


bool SIMinput::parseLinSolTag (const tinyxml2::XMLElement* elem)
{
  if (!strcasecmp(elem->Value(),"class"))
  {
    if (elem->FirstChild())
      opt.setLinearSolver(elem->FirstChild()->Value());
    utl::getAttribute(elem,"fixzeros",fixZeros);
  }

  return true;
}


static bool noDumpDataYet = true; //!< To read only once in adaptive loops

bool SIMinput::parseOutputTag (const tinyxml2::XMLElement* elem)
{
  if (strcasecmp(elem->Value(),"dump_lhs_matrix") &&
      strcasecmp(elem->Value(),"dump_rhs_vector") &&
      strcasecmp(elem->Value(),"dump_sol_vector"))
    return opt.parseOutputTag(elem);

  if (elem->FirstChild() && noDumpDataYet)
  {
    IntVec steps;
    DumpData dmp;
    std::string format = "flat";
    utl::getAttribute(elem,"format",format);
    utl::getAttribute(elem,"step",steps);
    utl::getAttribute(elem,"eps",dmp.eps);
    if (format == "matlab")
      dmp.format = LinAlg::MATLAB;
    else if (format == "matrix_market")
      dmp.format = LinAlg::MATRIX_MARKET;
    else if (format != "flat" && format != "plain")
    {
      IFEM::cout <<"  ** SIMinput::parseOutputTag: Unknown dump format \""
                 << format <<"\" (ignored)."<< std::endl;
      return true;
    }
    dmp.fname = elem->FirstChild()->Value();
    if (steps.empty())
      dmp.step.insert(1);
    else
      dmp.step.insert(steps.begin(),steps.end());
    if (toupper(elem->Value()[5]) == 'R')
      rhsDump.push_back(dmp);
    else if (toupper(elem->Value()[5]) == 'L')
    {
      // Note: Using the expand flag here to request dump of MEQN
      utl::getAttribute(elem,"meqn",dmp.expand);
      lhsDump.push_back(dmp);
    }
    else
    {
      // Dump solution either in equation order (default) or expanded DOF-order
      utl::getAttribute(elem,"expanded",dmp.expand);
      solDump.push_back(dmp);
    }
  }

  return true;
}


FunctionBase* SIMinput::parseDualTag (const tinyxml2::XMLElement* elem,
                                      int ftype)
{
  IFEM::cout <<"  Parsing <"<< elem->Value() <<">";

  int comp = 1, patch = 1;
  utl::getAttribute(elem,"comp",comp);
  utl::getAttribute(elem,"patch",patch);
  ASMbase* pch = this->getPatch(patch,true);
  if (!pch) return nullptr;

  double depth = 1.0, width = 0.0, eps = 0.0;
  double xi[3] = { 0.0, 0.0, 0.0 };
  RealArray u0(3,0.0);
  Vec3 X0, normal(1.0,0.0,0.0);
  utl::getAttribute(elem,"X0",X0);
  utl::getAttribute(elem,"normal",normal);
  utl::getAttribute(elem,"depth",depth);
  utl::getAttribute(elem,"width",width);
  Vec3Pair Xd;
  if (utl::getAttribute(elem,"X1",Xd.first) &&
      utl::getAttribute(elem,"X2",Xd.second) &&
      ftype == 2)
  {
    ftype = 3;
    depth = (Xd.second-Xd.first).length();
  }
  else if (utl::getAttribute(elem,"u0",xi[0])|
           utl::getAttribute(elem,"v0",xi[1])|
           utl::getAttribute(elem,"w0",xi[2]))
  {
    ftype = -ftype;
    pch->evalPoint(xi,u0.data(),X0);
    utl::getAttribute(elem,"eps",eps);
  }

  // In adaptive analysis, reduce the depth by a factor of 0.5 until dmin
  double dmin = depth; int skip = 1;
  utl::getAttribute(elem,"dmin",dmin);
  utl::getAttribute(elem,"skip",skip);
  for (int ref = skip; ref <= isRefined && depth > dmin; ref += skip)
    depth *= 0.5;

  if (ftype == 3 && skip <= isRefined)
  {
    double xi = 0.5*depth/(Xd.second-Xd.first).length();
    Xd.first  = xi*Xd.first  + (1.0-xi)*X0;
    Xd.second = xi*Xd.second + (1.0-xi)*X0;
  }

  if (patch > 0)
    IFEM::cout <<"\n\tpatch  = "<< patch;
  IFEM::cout <<"\n\tX0     = "<< X0;
  if (ftype == 3)
    IFEM::cout <<"\n\tX1     = "<< Xd.first <<"\n\tX2     = "<< Xd.second;
  else if (ftype > 0)
    IFEM::cout <<"\n\tnormal = "<< normal
               <<"\n\tdepth  = "<< depth <<", width = "<< width;
  else
    IFEM::cout <<"\n\teps    = "<< eps;
  IFEM::cout <<"\n\tcomp   = "<< comp << std::endl;

  if (ftype == 3 || ftype == -2)
    extrFunc.push_back(new DualVecFunc(comp,utl::Point(X0,u0),Xd,pch,eps));
  else if (ftype == -1)
    extrFunc.push_back(new DualRealFunc(utl::Point(X0,u0),Xd,pch,eps,comp));
  else if (nsd == 2)
  {
    if (ftype == 1)
      extrFunc.push_back(new DualRealFunc(X0,normal,depth,width,pch,-1));
    else
      extrFunc.push_back(new DualVecFunc(comp,X0,normal,depth,width,pch));
  }
  else if (nsd == 3)
  {
    Vec3 XZp(0.0,0.0,1.0);
    utl::getAttribute(elem,"XZp",XZp);
    if (ftype == 1)
      extrFunc.push_back(new DualRealFunc(X0,normal,XZp,depth,width,pch,-1));
    else
      extrFunc.push_back(new DualVecFunc(comp,X0,normal,XZp,depth,width,pch));
  }

  double weight = 0.0;
  utl::getAttribute(elem,"weight",weight);
  if (weight != 0.0)
  {
    if (!dualField)
      dualField = new FunctionSum(extrFunc.back(),weight);
    else if (FunctionSum* fs = dynamic_cast<FunctionSum*>(dualField); fs)
      fs->add(extrFunc.back(),weight);
  }

  return extrFunc.back();
}


bool SIMinput::parse (const tinyxml2::XMLElement* elem)
{
  bool result = true;
  if (!strcasecmp(elem->Value(),"discretization"))
    result = opt.parseDiscretizationTag(elem);
  else if (!strcasecmp(elem->Value(),"restart"))
    result = opt.parseRestartTag(elem);
  else if (!strcasecmp(elem->Value(),"initialcondition"))
    result = this->parseICTag(elem);
  else if (!strcasecmp(elem->Value(),"linearsolver"))
  {
    std::string solver;
    if (utl::getAttribute(elem,"class",solver,true))
      opt.setLinearSolver(solver);
    utl::getAttribute(elem,"fixzeros",fixZeros);
    if (utl::getAttribute(elem,"l2class",solver,true))
    {
      if (solver == "petsc")
        GlbL2::MatrixType = LinAlg::PETSC;
      else if (solver == "umfpack")
        GlbL2::MatrixType = LinAlg::UMFPACK;
    }
  }
  else if (!strcasecmp(elem->Value(),"eigensolver"))
    utl::getAttribute(elem,"mode",opt.eig);
  else if (!strcasecmp(elem->Value(),"postprocessing"))
    noDumpDataYet = lhsDump.empty() && rhsDump.empty();
  else
    result = this->SIMbase::parse(elem);

  // Create the default geometry if no patchfile is specified
  if (!strcasecmp(elem->Value(),"geometry") && this->getNoParamDim() > 0)
    if (!elem->FirstChildElement("patchfile") &&
        !elem->FirstChildElement("patches") &&
        !elem->FirstChildElement("patch"))
    {
      if (myModel.empty())
      {
        const tinyxml2::XMLElement* p = elem->FirstChildElement("partitioning");
        for (; p; p = p->NextSiblingElement("partitioning"))
          result &= this->parseGeometryTag(p);
      }

      myGen = this->getModelGenerator(elem);
      if (!myGen)
        return false;

      if (myModel.empty())
        myGen->createGeometry(*this);
      if (myPatches.empty())
        nGlPatches = myModel.size();

      myGen->createTopologySets(*this);
    }

  // Check if a characteristic model size is specified
  if (!strcasecmp(elem->Value(),"geometry"))
    utl::getAttribute(elem,"modelsize",ASMbase::modelSize);

  if (!strcasecmp(elem->Value(),"linearsolver"))
  {
    if (!mySolParams)
    {
      if (myProblem)
        mySolParams = new LinSolParams(myProblem->getLinearSystemType());
      else
        mySolParams = new LinSolParams();
    }
    result &= mySolParams->read(elem);
    if (GlbL2::MatrixType == LinAlg::PETSC)
    {
      const tinyxml2::XMLElement* l2 = elem->FirstChildElement("l2params");
      if (l2)
      {
        myGl2Params = new LinSolParams(LinAlg::SYMMETRIC);
        myGl2Params->read(l2);
      }
      else // Use regular solver parameters in the L2-projection
        myGl2Params = new LinSolParams(*mySolParams,LinAlg::SYMMETRIC);
      GlbL2::SolverParams = myGl2Params;
    }
  }

  const tinyxml2::XMLElement* child = elem->FirstChildElement();
  for (; child; child = child->NextSiblingElement())
    if (!strcasecmp(elem->Value(),"geometry"))
      result &= this->parseGeometryTag(child);
    else if (!strcasecmp(elem->Value(),"boundaryconditions"))
      result &= this->parseBCTag(child);
    else if (!strcasecmp(elem->Value(),"linearsolver"))
      result &= this->parseLinSolTag(child);
    else if (!strcasecmp(elem->Value(),"eigensolver"))
      result &= opt.parseEigSolTag(child);
    else if (!strcasecmp(elem->Value(),"postprocessing"))
      result &= this->parseOutputTag(child);
    else if (!strcasecmp(elem->Value(),"console"))
      result &= this->opt.parseConsoleTag(child);
    else if (!strcasecmp(elem->Value(),"discretization"))
      result &= opt.parseDiscretizationTag(child);

  return result;
}


int SIMinput::parseMaterialSet (const tinyxml2::XMLElement* elem, int mindex)
{
  std::string setName;
  utl::getAttribute(elem,"set",setName);
  int code = this->getUniquePropertyCode(setName);

  if (code == 0)
    utl::getAttribute(elem,"code",code);

  if (code > 0)
    if (this->setPropertyType(code,Property::MATERIAL,mindex))
      return mindex;

  return 0;
}


bool SIMinput::parseTopologySet (const tinyxml2::XMLElement* elem,
                                 IntVec& patches) const
{
  std::string setName;
  if (utl::getAttribute(elem,"set",setName))
  {
    TopologySet::const_iterator tit = myEntitys.find(setName);
    if (tit == myEntitys.end())
    {
      std::cerr <<" *** SIMinput::parseTopologySet: Undefined topology set \""
                << setName <<"\"."<< std::endl;
      return false;
    }

    patches.clear();
    for (const TopItem& top : tit->second)
      if (top.idim == (short int)this->getNoParamDim())
        patches.push_back(top.patch);
    if (!patches.empty())
      return true;

    std::cerr <<" *** SIMinput::parseTopologySet: Invalid topology set \""
              << setName <<"\" (no patches in this set)."<< std::endl;
    return false;
  }

  return this->parsePatchList(elem,patches);
}


bool SIMinput::parsePatchList (const tinyxml2::XMLElement* elem,
                               IntVec& patches) const
{
  int lowpatch = 1, uppatch = 1;
  if (utl::getAttribute(elem,"patch",lowpatch))
    uppatch = lowpatch;
  if (utl::getAttribute(elem,"lowerpatch",lowpatch))
    uppatch = myModel.size();
  utl::getAttribute(elem,"upperpatch",uppatch);

  if (lowpatch < 1 || uppatch > nGlPatches)
  {
    std::cerr <<" *** SIMinput::parsePatchList: Invalid patch indices, lower="
              << lowpatch <<" upper="<< uppatch <<"."<< std::endl;
    patches.clear();
    return false;
  }

  patches.resize(uppatch-lowpatch+1);
  std::iota(patches.begin(),patches.end(),lowpatch);
  return true;
}


const char** SIMinput::getPrioritizedTags () const
{
  // Tags to be parsed first, and in the order specified
  static const char* special[] = { "console", "discretization", "geometry", 0 };
  return special;
}


/*!
  This method is typically invoked by coupled simulators using shared grids.
  It is then invoked for the simulator that owns the grid to resolve the
  patch topology, in case the other simulators using the grid invokes
  SIMbase::preprocess() first.
*/

bool SIMinput::readTopologyOnly (const std::string& fileName)
{
  tinyxml2::XMLDocument doc;
  const tinyxml2::XMLElement* elem = this->loadFile(doc,fileName.c_str());
  if (!elem) return false;

  for (elem = elem->FirstChildElement("geometry"); elem;
       elem = elem->NextSiblingElement("geometry"))
    for (const tinyxml2::XMLElement* top = elem->FirstChildElement("topology");
         top; top = top->NextSiblingElement("topology"))
      if (!this->parseGeometryDimTag(top))
        return false;

  return (nGlbNodes = this->renumberNodes()) > 0;
}


/*!
  The default implementation returns an identity mapping.
*/

IntFunc* SIMinput::parseElemActivator (const std::string&,
                                       const std::string&) const
{
  return new IntFunc();
}


bool SIMinput::parse (char* keyWord, std::istream& is)
{
  char* cline = 0;
  if (!strncasecmp(keyWord,"PATCHES",7))
  {
    int npatch = atoi(keyWord+7);
    if (myModel.empty())
    {
      IFEM::cout <<"\nNumber of patches: "<< npatch << std::endl;
      for (int i = 0; i < npatch && (cline = utl::readLine(is)); i++)
      {
        std::ifstream is(cline);
        if (is.good())
        {
          IFEM::cout <<"\nReading patch file "<< cline << std::endl;
          if (ASMbase* pch = this->readPatch(is,i); pch)
            myModel.push_back(pch);
        }
        else
          std::cerr <<" *** SIMinput: Failure opening patch file \""
                    << cline <<"\"."<< std::endl;
      }

      if ((int)myModel.size() < npatch)
      {
        std::cerr <<" *** SIMinput::parse: Expected "<< npatch
                  <<" patches but could read only "<< myModel.size()
                  <<"."<< std::endl;
        return false;
      }
    }
    else // just read through the npatch next lines without doing anything
      for (int i = 0; i < npatch && utl::readLine(is); i++);
  }

  else if (!strncasecmp(keyWord,"PATCHFILE",9))
  {
    if (!myModel.empty())
      return true;

    size_t i = 9; while (i < strlen(keyWord) && isspace(keyWord[i])) i++;
    IFEM::cout <<"\nReading data file "<< keyWord+i << std::endl;
    std::ifstream isp(keyWord+i);
    this->readPatches(isp);

    if (myModel.empty())
    {
      std::cerr <<" *** SIMinput::parse: No patches read."<< std::endl;
      return false;
    }
  }

  else if (!strncasecmp(keyWord,"NODEFILE",8))
  {
    if (!this->createFEMmodel())
      return false;

    bool oneBasedIdx = keyWord[8] == '1';
    size_t i = (oneBasedIdx || keyWord[8] == '0') ? 9 : 8;
    while (i < strlen(keyWord) && isspace(keyWord[i])) i++;

    std::stringstream filenames(keyWord+i);
    for (size_t basis = 0; filenames.good(); basis++)
    {
      std::string filename;
      filenames >> filename;
      if (basis == 0 && filenames.good())
        basis = 1;

      std::ifstream isn(filename.c_str());
      if (!isn.good())
      {
        std::cerr <<" *** SIMinput::parse: Failure opening input file \""
                  << filename <<"\"."<< std::endl;
        return false;
      }

      if (basis < 2)
        IFEM::cout <<"\n";
      IFEM::cout <<"Reading data file "<< filename;
      if (basis > 0)
        IFEM::cout <<" (basis "<< basis <<")";
      IFEM::cout << std::endl;

      while (isn.good())
      {
        int patch = 0;
        isn >> patch;
        if (!oneBasedIdx) ++patch;
        int pid = this->getLocalPatchIndex(patch);
        if (pid < 0) return false;

        if (!this->readNodes(isn,pid-1,basis,oneBasedIdx))
        {
          std::cerr <<" *** SIMinput::parse: Failed to assign node numbers"
                    <<" for patch "<< patch <<"."<< std::endl;
          return false;
        }
      }
    }
  }

  else if (!strncasecmp(keyWord,"PROPERTYFILE",12))
  {
    bool oneBasedIdx = keyWord[12] == '1';
    size_t i = (oneBasedIdx || keyWord[12] == '0') ? 13 : 12;
    while (i < strlen(keyWord) && isspace(keyWord[i])) i++;

    std::ifstream isp(keyWord+i);
    if (!isp)
    {
      std::cerr <<" *** SIMinput::parse: Failure opening input file \""
                << std::string(keyWord+i) <<"\"."<< std::endl;
      return false;
    }

    IFEM::cout <<"\nReading data file "<< keyWord+i << std::endl;
    while (isp.good())
    {
      Property p;
      int ldim, lindex = 0;
      isp >> p.pindx >> p.patch >> ldim;
      if (ldim < (int)this->getNoParamDim())
        isp >> lindex;

      if (!oneBasedIdx)
      {
        // We always require the item indices to be 1-based
        ++p.patch;
        ++lindex;
      }

      p.ldim = ldim;
      p.lindx = lindex;
      p.patch = this->getLocalPatchIndex(p.patch);
      if (p.patch > 0 && isp.good())
        myProps.push_back(p);
    }
  }

  else if (!strncasecmp(keyWord,"DIRICHLET",9))
  {
    if (ignoreDirichlet) return true; // Ignore all boundary conditions

    int ndir = atoi(keyWord+9);
    IFEM::cout <<"\nNumber of Dirichlet properties: "<< ndir << std::endl;
    for (int i = 0; i < ndir && (cline = utl::readLine(is)); i++)
    {
      int code = atoi(strtok(cline," "));
      double d = (cline = strtok(nullptr," ")) ? atof(cline) : 0.0;
      IFEM::cout <<"\tDirichlet code "<< code <<": ";
      if (d == 0.0)
      {
        this->setPropertyType(code,Property::DIRICHLET);
        IFEM::cout <<"(fixed)";
      }
      else if (code > 0)
      {
        this->setPropertyType(-code,Property::DIRICHLET_INHOM);

        cline = strtok(nullptr," ");
        myScalars[code] = const_cast<RealFunc*>(utl::parseRealFunc(cline,d));
      }
      else
        IFEM::cout <<"(ignored)";
      IFEM::cout << std::endl;
    }
  }

  else if (!strncasecmp(keyWord,"PERIODIC",8))
  {
    if (!this->createFEMmodel())
      return false;

    int nper = atoi(keyWord+8);
    IFEM::cout <<"\nNumber of periodicities: "<< nper << std::endl;
    for (int i = 0; i < nper && (cline = utl::readLine(is)); i++)
    {
      int patch = atoi(strtok(cline," "));
      int pedir = (cline = strtok(nullptr," ")) ? atof(cline) : 1;
      if (patch < 1 || patch > (int)myModel.size())
      {
        std::cerr <<" *** SIMinput::parse: Invalid patch index "
                  << patch <<"."<< std::endl;
        return false;
      }
      IFEM::cout <<"\tPeriodic "<< char('H'+pedir) <<"-direction P"<< patch
                 << std::endl;
      myModel[patch-1]->closeBoundaries(pedir);
    }
  }

  else if (!strncasecmp(keyWord,"LINEARSOLVER",12))
  {
    std::cerr <<" *** SIMinput::parse: Reading linear solver parameters"
              <<" from flat file format is depreciated."<< std::endl;
    return false;
  }

  else if (!strncasecmp(keyWord,"PARTITIONING",12))
  {
    int nproc = atoi(keyWord+12);
    IFEM::cout <<"\nNumber of partitions: "<< nproc << std::endl;

    nGlPatches = 0;
    for (int i = 0; i < nproc && (cline = utl::readLine(is)); i++)
    {
      int proc  = atoi(strtok(cline," "));
      int first = atoi(strtok(nullptr," "));
      int last  = atoi(strtok(nullptr," "));

      if (last > nGlPatches)
        nGlPatches = last;

      if (proc == myPid && last >= first)
      {
        myPatches.resize(last-first+1);
        std::iota(myPatches.begin(),myPatches.end(),first);
      }
    }

    if (myPatches.empty())
    {
      std::cerr <<" *** SIMinput::parse: No partitioning input for processor "
                << myPid <<"."<< std::endl;
      return false;
    }
  }

  else if (!strncasecmp(keyWord,"VISUALIZATION",13))
  {
    cline = utl::readLine(is);
    if ((cline = strtok(cline," "))) opt.format = atoi(cline);
    if ((cline = strtok(nullptr," "))) opt.saveInc = atoi(cline);
  }

#ifdef SP_DEBUG
  // Since the same input file might be parsed by several substep solvers,
  // warnings on ignored keywords are issued when compiled in debug mode only.
  else if (isalpha(keyWord[0]))
    IFEM::cout <<"  ** SIMinput::parse: Unknown keyword \""
               << keyWord <<"\" (ignored)."<< std::endl;
#endif

  return true;
}


bool SIMinput::createFEMmodel (char resetNumb)
{
  if (resetNumb) ASMbase::resetNumbering();

  for (size_t i = 0; i < myModel.size(); i++)
  {
    myModel[i]->setGauss(opt.nGauss[0]); // in the case of immersed boundaries,
    // the number of Gauss quadrature points must be known at this point

    // The patch interfaces are connected while the input is parsed,
    // so the patch has to know before that.
    myModel[i]->setPiolaMapped(myProblem &&
                               (myProblem->getIntegrandType() &
                                Integrand::PIOLA_MAPPING));

    if (myModel[i]->isShared() && myModel[i]->hasXNodes())
    {
      // This patch shares its FE data with another patch, but has been assigned
      // additional nodes due to constraints in local coordinate systems,
      // Lagrange multipliers, etc. Need therefore to unshare the FE data.
      if (ASMbase* newPatch = myModel[i]->cloneUnShared(); newPatch)
      {
        IFEM::cout <<"\tNote: Unsharing FE data of P"<< 1+i << std::endl;
        newPatch->setGlobalNodeNums(myModel[i]->getMyNodeNums());
        delete myModel[i];
        myModel[i] = newPatch;
      }
    }
    else if (!myModel[i]->generateFEMTopology())
      return false;
    else if (myModel[i]->isShared() && resetNumb == 'Y')
      myModel[i]->setGlobalNodeNums(IntVec());
  }

  return true;
}


int SIMinput::getUniquePropertyCode (const std::string& setName, int code)
{
  if (setName.empty()) return 0;

  int cinc = code < 0 ? -1000000 : 1000000;
  if (code == 0) code = cinc;
  PropertyVec::const_iterator pit = myProps.begin();
  for (int trial = 0; pit != myProps.end(); trial++)
  {
    if (trial > 0) code += cinc;
    pit = std::find_if(myProps.begin(),myProps.end(),
                       [code](const Property& p)
                       { return abs(p.pindx) == abs(code); });
  }

  return this->createPropertySet(setName,code) ? code : 0;
}


bool SIMinput::createPropertySet (const std::string& setName, int pc)
{
  if (setName.empty()) return true;

  TopologySet::const_iterator tit = myEntitys.find(setName);
  if (tit == myEntitys.end())
  {
    std::cerr <<" *** SIMinput::createPropertySet: Undefined topology set \""
              << setName <<"\"."<< std::endl;
    return false;
  }

  if (std::find_if(myProps.begin(), myProps.end(), [pc](const Property& p)
                   { return abs(p.pindx) == pc; }) != myProps.end())
  {
    std::cerr <<" *** SIMinput::createPropertySet: Duplicated property code "
              << pc <<"."<< std::endl;
    return false;
  }

  // Create the actual property objects that are used during simulation
  for (const TopItem& top : tit->second)
    myProps.emplace_back(Property::UNDEFINED,pc,top.patch,
                         top.idim,top.item,0,top.closure);

  return true;
}


/*!
  Negative values on \a pindex are used to flag the use of local axes for
  Dirichlet boundary conditions as follows:
  \a pindex=-2 : Compute local axes directions directly at the Greville points.
  \a pindex=-3 : Compute local axes directions by projecting the local tangent
  direction onto the spline basis, to obtain directions at control points.
*/

size_t SIMinput::setPropertyType (int code, Property::Type ptype,
                                  int pindex, char basis)
{
  size_t nDefined = 0;
  for (PropertyVec::iterator p = myProps.begin(); p != myProps.end(); ++p)
    if (abs(p->pindx) == abs(code) && p->pcode == Property::UNDEFINED)
      if (p->patch <= myModel.size())
      {
        if (p->patch == 0 && ptype < Property::DIRICHLET)
          continue; // Only Dirichlet conditions for patch-less properties

        ++nDefined;
        p->pcode = ptype;
        if (basis > Property::NORMAL_BASIS)
          p->basis = basis;
        else if (ASMbase* pch = this->getPatch(p->patch); pch &&
                 abs(p->ldim)+1 == pch->getNoParamDim())
          // Normal-direction condition, see parseBCTag. The normal component
          // on a boundary which is constant in one parameter direction is
          // carried by the basis of that direction.
          // Negated to mark it as a normal-direction condition; the
          // simulator normalises it in preprocessA once it has seen it.
          p->basis = -(abs(p->lindx)+1)/2;
        else
        {
          std::cerr <<" *** SIMinput::setPropertyType: Direction 0 is only"
                    <<" available on a boundary of one less dimension than"
                    <<" the patch itself."<< std::endl;
          return 0;
        }

        if (ptype == Property::MATERIAL && pindex >= 0)
          p->pindx = pindex; // Index to material property container
        else if (ptype == Property::NEUMANN_ANASOL ||
                 ptype == Property::DIRICHLET_ANASOL)
        {
          // Let all analytical boundary condition properties receive the same
          // property code, because there can only be one analytical solution
          // for a given set of components.
          for (PropertyVec::iterator q = myProps.begin(); q != p; ++q)
            if (ptype == q->pcode && basis == q->basis &&
                abs(code) % 1000000 == abs(q->pindx) % 1000000)
            {
              p->pindx = abs(q->pindx);
              break;
            }
        }
        else if (ptype >= Property::DIRICHLET && pindex <= LOCAL_AXES)
        {
          if (ASMbase* pch = this->getPatch(p->patch); pch &&
              abs(p->ldim)+1 == pch->getNoParamDim())
          {
            p->lindx *= -1; // flag the use of local axis directions
            if (abs(p->ldim) == 2 && pindex < -10)
            {
              // Flag first local tangent direction ['x','z']
              p->ldim = (p->ldim/2)*('w'-pindex/10);
              pindex %= 10;
            }
            if (pindex == LOCAL_PROJECTED)
              p->lindx -= 10; // enable projection of the local axes definitions
            preserveNOrder = true; // because extra nodes might be added
          }
        }

        if (p->ldim != 0 && p->pindx > 0 && code < 0) // flag direct evaluation
          if (ptype >= Property::DIRICHLET_INHOM)
            p->pindx = -p->pindx;
      }

  return nDefined;
}


size_t SIMinput::setVecProperty (int code, Property::Type ptype,
                                 VecFunc* field, int pflag, char basis)
{
  if (field) myVectors[abs(code)] = field;
  return this->setPropertyType(code,ptype,pflag,basis);
}


bool SIMinput::setTracProperty (int code, Property::Type ptype,
                                TractionFunc* field)
{
  if (field) myTracs[code] = field;
  return this->setPropertyType(code,ptype);
}


bool SIMinput::setNeumann (const std::string& prop, const std::string& type,
                           int direction, int code)
{
  if ((direction == 0 && this->getNoFields() == 1) || direction > nsd)
  {
    RealFunc* f = utl::parseRealFunc(prop,type);
    if (!f)
      return false;
    else
      myScalars[code] = f;
  }
  else if (direction < 0 || this->getNoFields() == 1)
  {
    VecFunc* f = utl::parseVecFunc(prop,type);
    if (!f)
      return false;
    else
      myVectors[code] = f;
  }
  else
  {
    TractionFunc* f = utl::parseTracFunc(prop,type,direction);
    if (!f)
      return false;
    else
      myTracs[code] = f;
  }

  return this->setPropertyType(code,Property::NEUMANN);
}


IntVec SIMinput::getFunctionsForElements (const IntVec& elements)
{
  IntSet functions;
#ifdef HAS_LRSPLINE
  for (ASMbase* pch : myModel)
    if (ASMLRSpline* lrPch = dynamic_cast<ASMLRSpline*>(pch); lrPch)
      lrPch->getFunctionsForElements(functions,elements);
#ifdef SP_DEBUG
  size_t j = 0, k = 0;
  std::cout <<"SIMinput::getFunctionsForElements: nel="<< elements.size();
  for (int e : elements)  std::cout << ((++j)%10 == 1 ? '\n' : ' ') << e;
  std::cout <<"\nSIMinput::getFunctionsForElements: nfn="<< functions.size();
  for (int f : functions) std::cout << ((++k)%10 == 1 ? '\n' : ' ') << f;
  std::cout << std::endl;
#endif
#endif
  return IntVec(functions.begin(),functions.end());
}


/*!
  Refines all elements for which refC(X0) < refTol,
  where X0 is the element center.
*/

int SIMinput::refine (const RealFunc& refC, double refTol)
{
  IntVec elements;
  for (ASMbase* pch : myModel)
    if (ASMunstruct* uspch = dynamic_cast<ASMunstruct*>(pch); uspch)
      for (size_t iel = 1; iel <= pch->getNoElms(true); iel++)
        if (refC(uspch->getElementCenter(iel)) < refTol)
          elements.push_back(pch->getElmID(iel)-1);

  if (elements.empty())
    return 0; // no refinement

  LR::RefineData prm(true);
  prm.options = { 10, 1, 2, 0, nGlPatches > 1 ? -1 : 1 };
  prm.elements = this->getFunctionsForElements(elements);
  if (!this->refine(prm))
    return -1;

  // Must regenerate the MLGE arrays here, in case of multi-level refinement,
  // since needed by the getFunctionsForElements() method above
  ASMbase::resetNumbering();
  for (ASMbase* pch : myModel)
    if (!pch->generateFEMTopology())
      return -2;

  return isRefined;
}


bool SIMinput::refine (const LR::RefineData& prm)
{
  Vectors svec;
  return this->refine(prm,svec);
}


bool SIMinput::refine (const LR::RefineData& prm, Vector& sol)
{
  if (sol.empty())
    return this->refine(prm);

  Vectors svec = {sol};
  if (!this->refine(prm,svec))
    return false;

  sol.swap(svec.front());
  return true;
}


/*!
  This method is overridden to also clear the #myInterfaces member of this class.
*/

void SIMinput::clearProperties ()
{
  myInterfaces.clear();
  this->SIMbase::clearProperties();
}


bool SIMinput::refine (const LR::RefineData& prm, Vectors& sol)
{
  isSaved = false;
  if (myModel.empty())
    return false;

  std::vector<ASMunstruct*> pch(myModel.size(),nullptr);
  for (size_t i = 0; i < myModel.size(); i++)
    if (!(pch[i] = dynamic_cast<ASMunstruct*>(myModel[i])))
    {
      std::cerr <<" *** SIMinput::refine: Model is not constructed from"
                <<" unstructured (ASMunstruct) patches."<< std::endl;
      return false;
    }
    else if (nGlPatches == 1)
    {
      // Single patch models only pass refinement call to the ASM level
      if (!pch[i]->refine(prm,sol))
        return false;

      ++isRefined;
      return true;
    }

  if (!prm.errors.empty()) // refinement by true_beta
  {
    std::cerr <<" *** SIMinput::refine: True beta refinement not"
              <<" implemented for multi-patch models."<< std::endl;
    return false;
  }

  // Multi-patch models need to pass refinement indices over patch boundaries
  std::vector<IntSet> refineIndices(myModel.size());
  std::vector<IntSet> conformingIndices(myModel.size());
  bool changed = !this->getPatch(1)->isShared();
  while (changed) {
    changed = false;
    for (size_t i = 0; i < myModel.size(); i++)
    {
      // Extract local indices from the vector of global indices
      for (int k : prm.elements)
      {
        int locId;
        if (prm.MLGN.empty())
          locId = myModel[i]->getNodeIndex(k+1)-1;
        else
          locId = utl::findIndex(prm.MLGN[i],k);
        if (locId >= 0 && refineIndices[i].insert(locId).second)
          changed = true;
      }

      // Fetch boundary nodes covered (may need to pass this to other patches)
      IntVec bndry_nodes = pch[i]->getBoundaryCovered(refineIndices[i]);

      // DESIGN NOTE: It is tempting here to use patch connectivity information.
      // However, this does not account (in the general case)
      // for cross-connections in L-shape geometries, i.e.,
      //
      // +-----+
      // | #1  |
      // |     |         patch #1 (edge 3) connected to patch #2 (edge 4)
      // +-----+-----+   patch #2 (edge 2) connected to patch #3 (edge 1)
      // | #2  | #3  |
      // |     |     |   we need to pass the corner index of patch #3 (vertex 3)
      // +-----+-----+   to patch #1 (vertex 2), but this connection is not
      //                 guaranteed to appear in the input file

      for (int k : bndry_nodes)
      {
        // Check if this boundary node appears on other patches
        int globId;
        if (prm.MLGN.empty())
          globId = myModel[i]->getNodeID(k+1);
        else
          globId = prm.MLGN[i][k];
        for (size_t j = 0; j < myModel.size(); j++)
          if (j != i)
          {
            int locId;
            if (prm.MLGN.empty())
              locId = myModel[j]->getNodeIndex(globId)-1;
            else
              locId = utl::findIndex(prm.MLGN[j],globId);
            if (locId >= 0)
            {
              conformingIndices[j].insert(locId);
              conformingIndices[i].insert(k);
            }
          }
      }
    }

    for (size_t i = 0; i < pch.size(); i++)
    {
      const size_t n0 = refineIndices[i].size();
      pch[i]->extendRefinementDomain(refineIndices[i],conformingIndices[i]);
      if (refineIndices[i].size() > n0)
        changed = true;
    }
  }

  Vectors lsols;
  lsols.reserve(sol.size()*myModel.size());
  for (size_t i = 0; i < myModel.size(); i++)
  {
    LR::RefineData prmloc(prm);
    prmloc.elements = IntVec(refineIndices[i].begin(),refineIndices[i].end());

    Vectors lsol(sol.size());
    for (size_t j = 0; j < sol.size(); j++)
      this->extractPatchSolution(sol[j], lsol[j], myModel[i],
                                 sol[j].size() / this->getNoNodes());
    if (!pch[i]->refine(prmloc,lsol))
      return false;
    lsols.insert(lsols.end(),lsol.begin(),lsol.end());
  }
  sol.swap(lsols);
  ++isRefined;
  return true;
}


size_t SIMinput::ownFieldComponents (const RealArray& field, int basis,
                                     const std::string& name) const
{
  const int ibas = basis < 1 ? 1 : basis;
  const size_t gnod = this->getNoNodes(ibas);
  size_t ncmp = 0;
  if (gnod > 0 && field.size()%gnod == 0)
    ncmp = field.size()/gnod;

  if (ncmp < 1 || ncmp > 0xff)
  {
    std::cerr <<" *** SIMinput::ownFieldComponents: \""<< name
              <<"\" holds "<< field.size() <<" value(s), which is not a"
              <<" whole\n     number of components over the "<< gnod
              <<" node(s) of basis "<< ibas <<"."<< std::endl;
    return 0;
  }

  return ncmp;
}


int SIMinput::readBasis (HDF5Reader& reader, const ICInfo& it,
                         PatchVec& basisVec)
{
  std::stringstream str;
  str << it.geo_level << "/" << it.file_basis << "/basis";
  const int nPatches = reader.getFieldSize(str.str());
  if (!basisVec.empty())
    return nPatches;

  CharVec nf(1,this->getNoFields(it.basis));
  for (int i = 0; i < nPatches; i++)
    if (this->getLocalPatchIndex(i+1) > 0)
    {
      std::stringstream path, spg2;
      path << it.geo_level << "/" << it.file_basis << "/basis/" << i+1;
      std::string pg2;
      reader.readString(path.str(),pg2);
      spg2 << pg2;
      basisVec.push_back(this->readPatch(spg2,i,nf));
    }

  return nPatches;
}


bool SIMinput::setInitialCondition (SIMdependency* fieldHolder,
                                    const std::string& fileName,
                                    const InitialCondVec& info)
{
  HDF5Reader hdf5reader(fileName,adm);

  std::map<std::string,PatchVec> basisMap;

  // Loop over the initial conditions
  bool ok = true;
  for (const ICInfo& it : info)
  {
    // Do we have this field?
    RealArray* field = fieldHolder->getField(it.sim_field);
    if (!field) continue;

    if (!adm.dd.isPartitioned() || adm.getProcId() == 0) {
      PatchVec& basisVec = basisMap[it.file_basis];
      const int nPatches = this->readBasis(hdf5reader,it,basisVec);

      const int ibas = it.basis < 1 ? 1 : it.basis;

      const bool isSol = field->size() == this->getNoDOFs();
      const size_t ncmpF = isSol ? 0 : this->ownFieldComponents(*field,it.basis,
                                                                 it.sim_field);
      if (!isSol && ncmpF < 1)
        ok = false;

      // Load result field, patch by patch
      for (int i = 0; ok && i < nPatches; i++)
      {
        int p = this->getLocalPatchIndex(i+1);
        if (p <= 0) continue;

        ASMbase* pch = myModel[p-1];
        Vector loc, newloc;
        std::stringstream str;
        str << it.file_level <<"/"
            << it.file_basis <<"/fields/"
            << it.file_field <<"/"<< i+1;
        hdf5reader.readVector(str.str(), loc);

        const size_t srcNod = basisVec[p-1]->getNoNodes(1);
        if (srcNod < 1 || loc.size() < srcNod || loc.size()%srcNod > 0)
        {
          std::cerr <<" *** SIMinput::setInitialCondition: \""<< it.file_field
                    <<"\" holds "<< loc.size() <<" value(s), which is not a"
                    <<" whole\n     number of components over the "<< srcNod
                    <<" node(s) it is stored on."<< std::endl;
          ok = false;
          break;
        }

        basisVec[p-1]->copyParameterDomain(pch);
        if (!pch->evaluate(basisVec[p-1], loc, newloc, it.basis))
          continue;

        const size_t nnod = pch->getNoNodes(ibas);
        const size_t ofs = it.component > 0 ? it.component-1 : 0;

        if (pch->getNoBasis() > 1 && it.basis < 1)
        {
          std::cerr <<" *** SIMinput::setInitialCondition: \""<< it.sim_field
                    <<"\" names no basis, which the mixed patch "<< i+1
                    <<" needs it to."<< std::endl;
          ok = false;
          break;
        }

        if (!isSol && pch->getNoBasis() > 1)
        {
          std::cerr <<" *** SIMinput::setInitialCondition: \""<< it.sim_field
                    <<"\" is not the solution, which is the only vector a"
                    <<" mixed\n     basis can read an initial condition onto."
                    << std::endl;
          ok = false;
          break;
        }

        const unsigned char nndof = isSol ? pch->getNoFields(it.basis) : ncmpF;

        if (nnod < 1 || newloc.size()%nnod > 0)
        {
          std::cerr <<" *** SIMinput::setInitialCondition: \""<< it.file_field
                    <<"\" has "<< newloc.size() <<" value(s), which is not a"
                    <<" whole\n     number of components over the "<< nnod
                    <<" node(s) of basis "<< static_cast<int>(it.basis)
                    <<"."<< std::endl;
          ok = false;
          break;
        }

        const size_t ncmp = newloc.size()/nnod;
        if (ncmp < 1 || ofs + ncmp > nndof)
        {
          std::cerr <<" *** SIMinput::setInitialCondition: \""<< it.file_field
                    <<"\" has "<< ncmp <<" component(s), which do not fit in"
                    <<" the\n     "<< static_cast<int>(nndof) <<" of basis "
                    << static_cast<int>(it.basis) <<" from component "
                    << ofs+1 <<" on."<< std::endl;
          ok = false;
          break;
        }

        if (ncmp == nndof && ofs == 0)
          pch->injectNodeVec(newloc, *field, nndof, it.basis);
        else
        {
          Vector nodal;
          pch->extractNodeVec(*field, nodal, nndof, it.basis);
          for (size_t n = 0; n < nnod; n++)
            for (size_t c = 0; c < ncmp; c++)
              nodal[n*nndof+ofs+c] = newloc[n*ncmp+c];
          pch->injectNodeVec(nodal, *field, nndof, it.basis);
        }
      }
    }

    if (adm.dd.isPartitioned())
    {
      IntVec status(1, ok ? 1 : 0);
      adm.broadcast(status, 0);
      if (status.front() != 0)
        adm.broadcast(*field, 0);
      else
        ok = false;
    }
#ifdef HAVE_MPI
    // Every rank reads the patches it holds, so one of them refusing has to
    // refuse for all of them. They enter whatever comes after this together
    // or not at all, and what comes after is another simulator's collectives
    else if (adm.isParallel())
      ok = adm.allReduce(ok ? 1 : 0, MPI_MIN) != 0;
#endif

    if (!ok)
      break;
  }

  // Clean up basis patches
  for (const std::pair<const std::string,PatchVec>& itb : basisMap)
    for (ASMbase* pch : itb.second)
      delete pch;

  return ok;
}


namespace
{
  /*!
    \brief The vector function of the components of an initial condition.
  */

  class ComponentFunc : public VecFunc
  {
  public:
    //! \brief The constructor sets the number of components.
    explicit ComponentFunc(size_t n) : VecFunc(n), comps(n) {}

    //! \brief Defines a component, zero where none is given.
    void setComponent(size_t c, RealFunc* f) { comps[c].reset(f); }

  protected:
    //! \brief Evaluates the components at a point.
    Vec3 evaluate(const Vec3& X) const override
    {
      Vec3 result;
      for (size_t c = 0; c < comps.size() && c < 3; c++)
        if (comps[c])
          result[c] = (*comps[c])(X);
      return result;
    }

  private:
    std::vector<std::unique_ptr<RealFunc>> comps; //!< The components
  };
}


bool SIMinput::setInitialConditions (SIMdependency* fieldHolder)
{
  if (!fieldHolder)
    fieldHolder = this;

  bool result = true;
  std::map<std::string,ICompVec> mapped;
  for (const std::pair<const std::string,InitialCondVec>& it : myICs)
    if (it.first != "nofile")
      result &= this->setInitialCondition(fieldHolder,it.first,it.second);
    else for (const ICInfo& ic : it.second)
      if (int c = this->mappedComponent(ic); c > 0)
      {
        ICompVec& comps = mapped[ic.sim_field];
        comps.resize(this->getNoSpaceDim(),nullptr);
        comps[c-1] = &ic;
      }
      else
        result &= this->setInitialFunction(fieldHolder,ic);

  for (const std::pair<const std::string,ICompVec>& it : mapped)
    result &= this->setInitialMapped(fieldHolder,it.first,it.second);

  return result;
}


bool SIMinput::setInitialFunction (SIMdependency* fieldHolder,
                                   const ICInfo& ic)
{
  // Do we have this field?
  RealArray* field = fieldHolder->getField(ic.sim_field);
  if (!field)
    return true;

  // A field other than the solution vector has a whole number of components
  // in each node of the basis, as when read from file. The solution vector
  // has the components of the basis.
  size_t nFields = this->getNoFields(ic.basis);
  if (field->size() != this->getNoDOFs())
  {
    for (const ASMbase* pch : myModel)
      if (pch->getNoBasis() > 1)
      {
        std::cerr <<" *** SIMinput::setInitialFunction: \""<< ic.sim_field
                  <<"\" is not the solution, which is the only vector a"
                  <<" mixed\n     basis can project an initial condition onto."
                  << std::endl;
        return false;
      }
    if ((nFields = this->ownFieldComponents(*field,ic.basis,ic.sim_field)) < 1)
      return false;
  }
  const int comp = std::max(static_cast<int>(ic.component),1) - 1;
  if (field->size() != this->getNoDOFs() && comp >= static_cast<int>(nFields))
  {
    std::cerr <<" *** SIMinput::setInitialFunction: \""<< ic.sim_field
              <<"\" has "<< nFields <<" component(s), not component "
              << comp+1 <<"."<< std::endl;
    return false;
  }

  IFEM::cout <<"\nLoading initial condition for \""<< ic.sim_field
             <<"\" component "<< (int)ic.component
             <<"\nfrom "<< ic.file_field <<" function";
  RealFunc* fn = utl::parseRealFunc(ic.function,ic.file_field);
  IFEM::cout << std::endl;
  bool result = fn ? this->project(*field,fn,ic.basis,comp,nFields) : false;
  delete fn;
  return result;
}



int SIMinput::mappedComponent (const ICInfo& ic) const
{
  if (!myProblem || !(myProblem->getIntegrandType() & Integrand::PIOLA_MAPPING))
    return 0;

  // The physical component the basis and the component in it stand for
  const int c = ic.basis + std::max(static_cast<int>(ic.component),1) - 1;
  if (ic.basis < 1 || c > static_cast<int>(this->getNoSpaceDim()))
    return 0;

  for (const ASMbase* pch : myModel)
    if (pch->dofsFollowParametrization(ic.basis))
      return c;

  return 0;
}


bool SIMinput::setInitialMapped (SIMdependency* fieldHolder,
                                 const std::string& name,
                                 const ICompVec& comps)
{
  // Do we have this field?
  RealArray* field = fieldHolder->getField(name);
  if (!field)
    return true;

  // The fit is injected over the degrees of freedom of the mapped bases
  if (field->size() != this->getNoDOFs())
  {
    std::cerr <<" *** SIMinput::setInitialMapped: \""<< name <<"\" is not"
              <<" the solution, which is the only vector a Piola mapped\n"
              <<"     pair can project an initial condition onto."<< std::endl;
    return false;
  }

  // The fit is solved with whatever this simulator gives a projection
  GlbL2::Guard guard;
  GlbL2::SolverParams = myGl2Params;
  GlbL2::Adm = &adm;

  const size_t nsd = this->getNoSpaceDim();

  // The fit gives each mapped basis one value to the node, which is what
  // the mapping carries: a basis of more fields is refused here as it is
  // where the mapped solution is evaluated
  for (size_t b = 1; b <= nsd; b++)
    if (this->getNoFields(b) != 1)
    {
      std::cerr <<" *** SIMinput::setInitialMapped: Piola mapping requires a"
                <<" single field on each mapped basis, and basis "<< b
                <<" has "<< this->getNoFields(b) <<"."<< std::endl;
      return false;
    }

  bool parsed = true;
  ComponentFunc fn(nsd);
  for (size_t c = 0; c < nsd && c < comps.size(); c++)
    if (const ICInfo* ic = comps[c]; ic)
    {
      IFEM::cout <<"\nLoading initial condition for \""<< name
                 <<"\" mapped component "<< c+1
                 <<"\nfrom "<< ic->file_field <<" function";
      RealFunc* f = utl::parseRealFunc(ic->function,ic->file_field);
      IFEM::cout << std::endl;
      if (f)
        fn.setComponent(c,f);
      else
        parsed = false; // a component which is given but unreadable is not
    }                   // the zero a component left out stands for

  if (!parsed)
    return false;

  const int mapping = myProblem->getIntegrandType() & Integrand::PIOLA_MAPPING;

  bool result = true;
  for (ASMbase* pch : myModel)
  {
    // The condition is placed at the start, which is the time the patches
    // are asked whether they are active at: the flag they cache says they
    // are until something has asked
    if (pch->empty() || pch->inActive(0.0))
      continue; // skip empty or inactive patches

    Vector coefs;
    if (!pch->L2projectionPiola(coefs,fn,mapping))
    {
      std::cerr <<" *** SIMinput::setInitialMapped: Failed to project the"
                <<" initial condition of \""<< name <<"\" onto the mapped"
                <<" bases of patch "<< pch->idx+1 <<"."<< std::endl;
      result = false;
      continue;
    }

    // The coefficients of each mapped basis
    size_t ofs = 0;
    for (size_t b = 1; b <= nsd; b++)
    {
      const size_t n = pch->getNoNodes(b);
      RealArray bcoefs(coefs.begin()+ofs, coefs.begin()+ofs+n);
      result &= pch->injectNodeVec(bcoefs,*field,1,b);
      ofs += n;
    }
  }

  return result;
}


bool SIMinput::hasIC (const std::string& name) const
{
  for (const std::pair<const std::string,InitialCondVec>& it : myICs)
    for (const ICInfo& ic : it.second)
      if (ic.sim_field.compare(0,name.size(),name) == 0)
        return true;

  return false;
}


bool SIMinput::saveBasis (SerializeMap& data) const
{
  if (isSaved) return true; // the basis is already saved
  if (!isRefined) return true; // no need to save unrefined basis

  std::ostringstream str;
  str << isRefined <<" "<< myModel.size();
  for (const ASMbase* pch : myModel)
    str <<" "<< pch->getMinimumSize();
  for (const ASMbase* pch : myModel)
    pch->write(str);
  data[this->getName()+"::basis"] = str.str();

  IFEM::cout <<"  New basis serialized "<< str.str().size() << std::endl;
  const_cast<SIMinput*>(this)->isSaved = true;
  return true;
}


bool SIMinput::restoreBasis (const SerializeMap& data)
{
  SerializeMap::const_iterator it = data.find(this->getName()+"::basis");
  if (it == data.end()) return true; // no refined basis yet

  std::istringstream str(it->second);
  size_t i, n = 0;
  str >> isRefined >> n;
  RealArray sMin(n,0.0);
  for (i = 0; i < n && str.good(); i++)
    str >> sMin[i];
  if (!str.good() || !this->readPatches(str,nullptr))
    return false;

  for (i = 0; i < n && i < myModel.size(); i++)
    if (sMin[i] > 0.0)
    {
      myModel[i]->setMinimumSize(sMin[i]);
      IFEM::cout <<"     element size";
      if (myModel.size() > 1)
        IFEM::cout <<" (patch "<< myModel[i]->idx+1 <<")";
      IFEM::cout <<": "<< sMin[i] << std::endl;
    }

  if (myPatches.empty())
    nGlPatches = myModel.size();

  return true;
}


int SIMinput::restartBasis (const std::string& restartFile, int restartStep)
{
  if (restartFile.empty()) return 0; // No restart

  ProcessAdm dummyAdm;
  HDF5Restart hdf(restartFile,dummyAdm);
  HDF5Restart::SerializeData data;
  restartStep = hdf.readData(data,restartStep,true);
  if (restartStep == 0 || data.empty())
  {
    IFEM::cout <<"\n  ** SIMinput: No serialized basis yet,"
               <<" restarting on initial mesh.\n"<< std::endl;
    return 1; // No refined basis serialized
  }

  SerializeMap::const_iterator it = data.find(this->getName()+"::basis");
  if (it != data.end() && it->second.size() < 12)
  {
    // Index of the time level containing the most recent basis was stored
    int basisStep = atoi(it->second.c_str());
    if (basisStep >= 0 && basisStep <= restartStep)
      restartStep = hdf.readData(data,basisStep,true);
    else
      restartStep = -1;
  }

  if (restartStep >= 0)
  {
    IFEM::cout <<"\n === Reading serialized basis ==="
               <<"\n     file = "<< restartFile
               <<"\n     step = "<< restartStep << std::endl;
    if (this->restoreBasis(data))
      return restartStep+1;
    else
      restartStep = -2;
  }

  std::cerr <<"\n *** SIMinput: Failed to read restart basis."<< std::endl;
  return restartStep;
}


bool SIMinput::deSerialize (const SerializeMap&)
{
  std::cerr <<" *** SIMinput::deSerialize: Must be implemented in sub-class.\n"
            <<"     Restart not supported for \""<< this->getName() <<"\"."
            << std::endl;
  return false;
}


IntMat SIMinput::getElmConnectivities () const
{
  IntMat neigh(this->getNoElms());
  for (const ASMbase* pch : myModel)
    pch->getElmConnectivities(neigh);

  for (const ASM::Interface& iface : myInterfaces)
    if (iface.dim == static_cast<int>(nsd)-1)
    {
      IntVec sElms, mElms;
      myModel[iface.slave-1]->getBoundaryElms(iface.sidx, sElms, iface.orient);
      myModel[iface.master-1]->getBoundaryElms(iface.midx, mElms, 0);
      DomainDecomposition::OrientIterator iter(myModel[iface.slave-1],
                                               iface.orient, iface.sidx);

      IntVec::const_iterator m_node = mElms.begin();
      for (int s_node : iter)
      {
        if (opt.discretization < ASM::LRSpline) {
          neigh[sElms[s_node]][iface.sidx-1] = *m_node;
          neigh[*m_node][iface.midx-1] = sElms[s_node];
        }
        else {
          neigh[sElms[s_node]].push_back(*m_node);
          neigh[*m_node].push_back(sElms[s_node]);
        }
        ++m_node;
      }
    }

  return neigh;
}


const TopEntity& SIMinput::getEntity (const std::string& name) const
{
  TopologySet::const_iterator tit = myEntitys.find(name);
  if (tit != myEntitys.end()) return tit->second;

  static TopEntity emptyEntity;
  return emptyEntity;
}


SIMinput::IdxVec3* SIMinput::getDiscretePoint (int idx)
{
  return idx < 0 || idx >= (int)myTopPts.size() ? nullptr : &myTopPts[idx];
}


bool SIMinput::getTopItemNodes (const TopItem& titem, IntVec& glbNodes) const
{
  if (ASMbase* pch = this->getPatch(titem.patch); pch)
    pch->getBoundaryNodes(titem.item,glbNodes);
  else if (!titem.patch && titem.item >= 0 && titem.item < (int)myTopPts.size())
    glbNodes.push_back(myTopPts[titem.item].first);
  else
    return false;

  return true;
}
