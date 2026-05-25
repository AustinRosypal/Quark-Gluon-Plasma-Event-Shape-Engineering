#include <TSystem>

class StMaker;
class StChain;
class StPicoDstMaker;

StChain *chain;
//void DoESE(const Int_t nEv=2500,const Char_t *inputFile="lists/mediumbatch.list", const Char_t *outputFile="out/testing_storage.root")
void DoESE(const Int_t nEv=9000,const Char_t *inputFile="/home/ajrosy99/star/localtest.picoDst.root", const Char_t *outputFile="out/testing_local.root")
{

//Load all the System libraries
int nEvents=nEv;
gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
loadSharedLibraries();

double nminbias=0, sumz=0, sumz2=0, sumzy=0, sumy=0, sumzx=0, sumx=0;

gSystem->Load("StPicoEvent");
gSystem->Load("StPicoDstMaker");
gSystem->Load("StRefMultCorr_ESE");
gSystem->Load("$FASTJET/lib/libfastjet");
gSystem->Load("$FASTJET/lib/libfastjettools");
gSystem->Load("ESEMaker");
gSystem->Load("StEpdUtil");

chain = new StChain();

StPicoDstMaker *picoMaker =0X0; 
StPicoDstMaker::PicoIoMode IoMode = 2;
cout<<"Input file is "<<inputFile<<endl;
picoMaker = new StPicoDstMaker(IoMode,inputFile,"picoDst");

ESEMaker *anaMaker = new ESEMaker("ana",picoMaker,/*profile,*/outputFile);

chain->Init();
cout<<"chain->Init();"<<endl;
int total = picoMaker->chain()->GetEntries();
cout << " Total entries = " << total << endl;
if(nEvents>total||nEvents<0) nEvents = total;
cout<<"Number of Events = "<<nEvents<<endl;
for (Int_t i=0; i<nEvents; i++){
  if(i%1000==0){
	 cout << "Working on eventNumber " << i << endl;
  }	
	chain->Clear();
	int iret = chain->Make(i);
	if (iret) { cout << "Bad return code!" << iret << endl; break;}
//	total++;
	}

//	cout<<"Number of passed events is "<<nminbias<<endl; 
	cout << endl;	
	cout << "****************************************** " << endl;
	cout << "Work done... now its time to close up shop!"<< endl;
	cout << "****************************************** " << endl;
	chain->Finish();
	cout << "****************************************** " << endl;

	delete chain;
}
