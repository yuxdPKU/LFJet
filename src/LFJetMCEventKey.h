#ifndef LFJETMC_EVENTKEY_H
#define LFJETMC_EVENTKEY_H

#include <string>

class PHCompositeNode;
class TTree;

namespace LFJetMC
{
class EventKey
{
 public:
  bool read(PHCompositeNode* topNode);
  void branch(TTree* tree);

  int run = -1;
  int segment = -1;
  int event = -1;

 private:
  std::string m_currentFile;
  int m_fileRun = -1;
};
}

#endif
