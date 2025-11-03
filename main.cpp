// main.cpp
// QuadTree compresor (imagen en grises)
// Carga imagen, construye QuadTree (por varianza), reconstruye, muestra MSE/PSNR,
// guarda/carga .bin del árbol y guarda PNG de la imagen reconstruida (B).
// Hecho para Code::Blocks + MinGW (Win32 + GDI+).

#include <windows.h>
#include <windowsx.h>
#include <commctrl.h>
#include <commdlg.h>
#include <gdiplus.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <string>
#include "resource.h"

using namespace Gdiplus;

HINSTANCE g_hInst = NULL;
ULONG_PTR g_GdiplusToken = 0;

const int GRID_SIZE = 320;        // lado (px) de cada panel de dibujo
const int LEFT_X  = 10,  LEFT_Y  = 10;
const int RIGHT_X = 350, RIGHT_Y = 10;

int    N       = 64;              // tamaño de trabajo NxN
double TH_VAR  = 200.0;           // umbral de varianza

int  A[256][256];                 // imagen muestreada (0..255)
int  B[256][256];                 // imagen reconstruida (0..255)
bool B_ready = false;

// ---------------------- NODO Y QUADTREE ----------------------
class Nodo {
public:
    bool hoja;
    uint8_t valor;
    Nodo *SI, *SD, *ID, *II;
    Nodo(bool h=false, uint8_t v=0): hoja(h), valor(v), SI(NULL), SD(NULL), ID(NULL), II(NULL) {}
};

class QuadTree {
public:
    Nodo* Raiz;
    QuadTree(): Raiz(NULL) {}
    ~QuadTree(){ Liberar(Raiz); }

    void Liberar(Nodo* r){
        if(!r) return;
        Liberar(r->SI); Liberar(r->SD); Liberar(r->ID); Liberar(r->II);
        delete r;
    }

    void MeanVar(int xi,int yi,int xf,int yf,double &mean,double &var){
        long long s=0,s2=0; int c=0;
        for(int y=yi;y<=yf;y++)
            for(int x=xi;x<=xf;x++){
                int v=A[y][x]; s+=v; s2+=v*v; c++;
            }
        if(c==0){ mean=0; var=0; return; }
        mean = (double)s/c;
        double ex2 = (double)s2/c;
        var = ex2 - mean*mean;
        if (var<0) var=0;
    }

    Nodo* Cons(int xi,int yi,int xf,int yf){
        if (xi>xf || yi>yf) return NULL;
        if (xi==xf && yi==yf) return new Nodo(true,(uint8_t)A[yi][xi]);

        double m,v; MeanVar(xi,yi,xf,yf,m,v);
        if (v <= TH_VAR){
            int mv=(int)(m+0.5); if(mv<0) mv=0; if(mv>255) mv=255;
            return new Nodo(true,(uint8_t)mv);
        }

        Nodo* r = new Nodo(false,0);
        int xm=(xi+xf)/2, ym=(yi+yf)/2;
        r->SI = Cons(xi,    yi,    xm,    ym);
        r->SD = Cons(xm+1,  yi,    xf,    ym);
        r->ID = Cons(xm+1,  ym+1,  xf,    yf);
        r->II = Cons(xi,    ym+1,  xm,    yf);
        return r;
    }

    void Construir(){ Liberar(Raiz); Raiz = Cons(0,0,N-1,N-1); }

    void RecFill(Nodo* r,int xi,int yi,int xf,int yf){
        if(!r) return;
        if(r->hoja){
            for(int y=yi;y<=yf;y++)
                for(int x=xi;x<=xf;x++)
                    B[y][x] = r->valor;
            return;
        }
        int xm=(xi+xf)/2, ym=(yi+yf)/2;
        RecFill(r->SI, xi,    yi,    xm,    ym);
        RecFill(r->SD, xm+1,  yi,    xf,    ym);
        RecFill(r->ID, xm+1,  ym+1,  xf,    yf);
        RecFill(r->II, xi,    ym+1,  xm,    yf);
    }

    void Reconstruir(){ for(int j=0;j<N;j++) for(int i=0;i<N;i++) B[j][i]=0; RecFill(Raiz,0,0,N-1,N-1); B_ready=true; }

    void Count(Nodo* r,int &nodes,int &leaves){
        if(!r) return; nodes++; if(r->hoja) leaves++;
        Count(r->SI,nodes,leaves); Count(r->SD,nodes,leaves);
        Count(r->ID,nodes,leaves); Count(r->II,nodes,leaves);
    }

    // Serialización: preorden (tag 1B: 0=hoja,1=interno); si hoja → valor(1B)
    void SaveNode(FILE* f, Nodo* r){
        if(!r) return;
        if(r->hoja){ uint8_t tag=0; fwrite(&tag,1,1,f); fwrite(&r->valor,1,1,f); }
        else{ uint8_t tag=1; fwrite(&tag,1,1,f); SaveNode(f,r->SI); SaveNode(f,r->SD); SaveNode(f,r->ID); SaveNode(f,r->II); }
    }
    bool Save(const char* path){
        FILE* f=fopen(path,"wb"); if(!f) return false;
        uint8_t magic[2]={'Q','T'}; fwrite(magic,1,2,f);
        uint16_t NN=(uint16_t)N; fwrite(&NN,2,1,f);
        fwrite(&TH_VAR,sizeof(double),1,f);
        SaveNode(f,Raiz);
        fclose(f); return true;
    }
    Nodo* LoadNode(FILE* f){
        uint8_t tag; if(fread(&tag,1,1,f)!=1) return NULL;
        if(tag==0){ uint8_t v; if(fread(&v,1,1,f)!=1) return NULL; return new Nodo(true,v); }
        Nodo* r=new Nodo(false,0);
        r->SI=LoadNode(f); r->SD=LoadNode(f); r->ID=LoadNode(f); r->II=LoadNode(f);
        return r;
    }
    bool Load(const char* path){
        FILE* f=fopen(path,"rb"); if(!f) return false;
        uint8_t m[2]; if(fread(m,1,2,f)!=2){ fclose(f); return false; }
        if(m[0]!='Q'||m[1]!='T'){ fclose(f); return false; }
        uint16_t NN=0; double th=0;
        if(fread(&NN,2,1,f)!=1){ fclose(f); return false; }
        if(fread(&th,sizeof(double),1,f)!=1){ fclose(f); return false; }
        N=(int)NN; TH_VAR=th; Liberar(Raiz); Raiz=LoadNode(f); fclose(f); return (Raiz!=NULL);
    }
};

QuadTree Q;

// ---------------------- UTILIDADES GDI+ ----------------------
static std::wstring AnsiToWide(const char* s){
    int len=MultiByteToWideChar(CP_ACP,0,s,-1,NULL,0);
    std::wstring w(len,L'\0'); MultiByteToWideChar(CP_ACP,0,s,-1,&w[0],len);
    if(!w.empty() && w.back()==L'\0') w.pop_back();
    return w;
}

static int GetEncoderClsid(const WCHAR* format, CLSID* pClsid){
    UINT num=0, size=0; GetImageEncodersSize(&num,&size);
    if(size==0) return -1;
    ImageCodecInfo* info=(ImageCodecInfo*)malloc(size);
    if(!info) return -1;
    GetImageEncoders(num,size,info);
    for(UINT j=0;j<num;++j){
        if(wcscmp(info[j].MimeType, format)==0){ *pClsid=info[j].Clsid; free(info); return j; }
    }
    free(info); return -1;
}

// ---------------------- CARGAR IMAGEN → A ----------------------
static bool LoadImageToA(HWND hWnd){
    char path[MAX_PATH]="";
    OPENFILENAMEA ofn={0};
    ofn.lStructSize=sizeof(ofn); ofn.hwndOwner=hWnd;
    ofn.lpstrFilter="Imagenes\0*.jpg;*.jpeg;*.png;*.bmp\0Todos\0*.*\0";
    ofn.lpstrFile=path; ofn.nMaxFile=MAX_PATH;
    ofn.Flags=OFN_FILEMUSTEXIST|OFN_PATHMUSTEXIST;
    ofn.lpstrTitle="Selecciona una imagen";
    if(!GetOpenFileNameA(&ofn)) return false;

    Bitmap bmp(AnsiToWide(path).c_str());
    if (bmp.GetLastStatus()!=Ok){ MessageBox(hWnd,"No se pudo cargar la imagen","Error",MB_ICONERROR); return false; }

    UINT W=bmp.GetWidth(), H=bmp.GetHeight();
    if (W==0 || H==0){ MessageBox(hWnd,"Imagen vacía","Error",MB_ICONERROR); return false; }

    for(int j=0;j<N;j++){
        for(int i=0;i<N;i++){
            UINT sx=(UINT)((i+0.5) * (double)W / (double)N);
            UINT sy=(UINT)((j+0.5) * (double)H / (double)N);
            if(sx>=W) sx=W-1; if(sy>=H) sy=H-1;
            Color c; bmp.GetPixel(sx,sy,&c);
            int g=(int)(0.299*c.GetR()+0.587*c.GetG()+0.114*c.GetB()+0.5);
            if(g<0) g=0; if(g>255) g=255;
            A[j][i]=g;
        }
    }
    B_ready=false; return true;
}

// ---------------------- GUARDAR PNG (B) ----------------------
static bool SaveBtoPNG(HWND hWnd, const char* path){
    if(!B_ready){
        MessageBox(hWnd,"Primero construye/compare para generar la imagen.","Info",MB_ICONINFORMATION);
        return false;
    }
    Bitmap bmp(N, N, PixelFormat32bppARGB);
    for(int y=0;y<N;y++)
        for(int x=0;x<N;x++){
            BYTE v=(BYTE)B[y][x]; Color c(255, v, v, v);
            bmp.SetPixel(x,y,c);
        }
    CLSID enc;
    if(GetEncoderClsid(L"image/png",&enc)<0){ MessageBox(hWnd,"No se encontró el encoder PNG","Error",MB_ICONERROR); return false; }
    Status st = bmp.Save(AnsiToWide(path).c_str(), &enc, NULL);
    return (st==Ok);
}

// ---------------------- DIBUJAR MATRIZ ----------------------
static void DrawGrid(HDC hdc,int X,int Y,int cellArea,int n,int data[256][256]){
    int cell = cellArea / n;
    HBRUSH oldB=(HBRUSH)SelectObject(hdc,GetStockObject(NULL_BRUSH));
    for(int j=0;j<n;j++){
        for(int i=0;i<n;i++){
            int v=data[j][i];
            HBRUSH b = CreateSolidBrush(RGB(v,v,v));
            HBRUSH old=(HBRUSH)SelectObject(hdc,b);
            Rectangle(hdc,X+i*cell,Y+j*cell,X+(i+1)*cell,Y+(j+1)*cell);
            SelectObject(hdc,old); DeleteObject(b);
        }
    }
    Rectangle(hdc, X, Y, X+n*cell, Y+n*cell);
    SelectObject(hdc,oldB);
}

// ---------------------- MÉTRICAS ----------------------
static void UpdateMetrics(HWND hwnd){
    if(!Q.Raiz){ SetDlgItemText(hwnd, IDC_METRICS, "Métricas: (sin datos)"); return; }

    int nodes=0, leaves=0; Q.Count(Q.Raiz,nodes,leaves);
    int compBytes = nodes + leaves;               // tag + valor
    int origBytes = N * N;                        // 1 byte por píxel

    Q.Reconstruir();

    long long se=0;
    for(int j=0;j<N;j++)
        for(int i=0;i<N;i++){
            long long d=(long long)A[j][i]- (long long)B[j][i];
            se += d*d;
        }
    double mse  = (double)se / (double)(N*N);
    double psnr = (mse<=0)? INFINITY : (10.0 * log10((255.0*255.0)/mse));

    char buf[256];
    if (psnr==INFINITY)
        sprintf(buf,"Original: %d B | Comprimido: %d B | Tasa: %.2fx\r\nTH_VAR: %.1f | MSE: %.3f | PSNR: ∞",
                origBytes, compBytes, compBytes? (double)origBytes/compBytes : 0.0, TH_VAR, mse);
    else
        sprintf(buf,"Original: %d B | Comprimido: %d B | Tasa: %.2fx\r\nTH_VAR: %.1f | MSE: %.3f | PSNR: %.2f dB",
                origBytes, compBytes, compBytes? (double)origBytes/compBytes : 0.0, TH_VAR, mse, psnr);

    SetDlgItemText(hwnd, IDC_METRICS, buf);
}

// ---------------------- DIÁLOGOS ARCHIVO ----------------------
static bool SaveTreeDialog(HWND hwnd, char* pathOut){
    pathOut[0]=0; OPENFILENAMEA o={0}; o.lStructSize=sizeof(o); o.hwndOwner=hwnd;
    o.lpstrFilter="QuadTree (*.bin)\0*.bin\0"; o.lpstrFile=pathOut; o.nMaxFile=MAX_PATH;
    o.Flags=OFN_OVERWRITEPROMPT; o.lpstrDefExt="bin"; o.lpstrTitle="Guardar .bin";
    return GetSaveFileNameA(&o);
}
static bool OpenTreeDialog(HWND hwnd, char* pathOut){
    pathOut[0]=0; OPENFILENAMEA o={0}; o.lStructSize=sizeof(o); o.hwndOwner=hwnd;
    o.lpstrFilter="QuadTree (*.bin)\0*.bin\0"; o.lpstrFile=pathOut; o.nMaxFile=MAX_PATH;
    o.Flags=OFN_FILEMUSTEXIST|OFN_PATHMUSTEXIST; o.lpstrTitle="Abrir .bin";
    return GetOpenFileNameA(&o);
}
static bool SavePNGDialog(HWND hwnd, char* pathOut){
    pathOut[0]=0; OPENFILENAMEA o={0}; o.lStructSize=sizeof(o); o.hwndOwner=hwnd;
    o.lpstrFilter="PNG (*.png)\0*.png\0"; o.lpstrFile=pathOut; o.nMaxFile=MAX_PATH;
    o.Flags=OFN_OVERWRITEPROMPT; o.lpstrDefExt="png"; o.lpstrTitle="Guardar imagen PNG";
    return GetSaveFileNameA(&o);
}

// ---------------------- PINTAR TODO ----------------------
static void PaintAll(HWND hwnd){
    PAINTSTRUCT ps; HDC hdc=BeginPaint(hwnd,&ps);
    TextOutA(hdc, LEFT_X,  LEFT_Y-12,  "Original (A)", 12);
    DrawGrid(hdc, LEFT_X,  LEFT_Y,  GRID_SIZE, N, A);
    TextOutA(hdc, RIGHT_X, RIGHT_Y-12, "Reconstruida (B)", 14);
    if(B_ready) DrawGrid(hdc, RIGHT_X, RIGHT_Y, GRID_SIZE, N, B);
    else Rectangle(hdc, RIGHT_X, RIGHT_Y, RIGHT_X+GRID_SIZE, RIGHT_Y+GRID_SIZE);
    EndPaint(hwnd,&ps);
}

// ---------------------- DLG MAIN ----------------------
BOOL CALLBACK DlgMain(HWND hwnd, UINT msg, WPARAM wParam, LPARAM lParam){
    switch(msg){
    case WM_INITDIALOG:{
        GdiplusStartupInput gi; GdiplusStartup(&g_GdiplusToken,&gi,NULL);
        for(int j=0;j<N;j++) for(int i=0;i<N;i++) A[j][i]=255; // inicia en blanco
        char t[16]; sprintf(t,"%.1f",TH_VAR); SetDlgItemText(hwnd, IDC_THVAR, t);
        SetDlgItemText(hwnd, IDC_NVAL, "64");
        return TRUE; }

    case WM_COMMAND:
        switch(LOWORD(wParam)){
        case IDC_LOADIMG:{
            // leer posibles cambios de N/TH_VAR
            char nb[16]; GetDlgItemText(hwnd, IDC_NVAL, nb, 15);
            int newN = atoi(nb); if(newN>=8 && newN<=256) N=newN;
            char tb[32]; GetDlgItemText(hwnd, IDC_THVAR, tb, 31);
            TH_VAR = atof(tb);

            if (LoadImageToA(hwnd)){
                Q.Construir(); Q.Reconstruir();
                UpdateMetrics(hwnd);
                InvalidateRect(hwnd,NULL,TRUE);
            }
        } return TRUE;

        case IDC_BUILD:{
            char nb[16]; GetDlgItemText(hwnd, IDC_NVAL, nb, 15);
            int newN = atoi(nb);
            char tb[32]; GetDlgItemText(hwnd, IDC_THVAR, tb, 31);
            TH_VAR = atof(tb);

            if(newN!=N){
                N=newN;
                MessageBox(hwnd,"Cambiaste N. Vuelve a cargar la imagen para remuestrear.","Aviso",MB_ICONINFORMATION);
                for(int j=0;j<N;j++) for(int i=0;i<N;i++) A[j][i]=255;
                B_ready=false;
                InvalidateRect(hwnd,NULL,TRUE);
                return TRUE;
            }
            Q.Construir(); Q.Reconstruir(); UpdateMetrics(hwnd);
            InvalidateRect(hwnd,NULL,TRUE);
        } return TRUE;

        case IDC_SAVETREE:{
            if(!Q.Raiz){ MessageBox(hwnd,"Primero construye el árbol.","Info",MB_ICONINFORMATION); break; }
            char p[MAX_PATH]=""; if(SaveTreeDialog(hwnd,p)){
                if(Q.Save(p)) MessageBox(hwnd,".bin guardado","OK",MB_OK);
                else MessageBox(hwnd,"No se pudo guardar","Error",MB_ICONERROR);
            }
        } return TRUE;

        case IDC_LOADTREE:{
            char p[MAX_PATH]=""; if(OpenTreeDialog(hwnd,p)){
                if(Q.Load(p)){ Q.Reconstruir(); UpdateMetrics(hwnd); InvalidateRect(hwnd,NULL,TRUE); }
                else MessageBox(hwnd,"No se pudo cargar","Error",MB_ICONERROR);
            }
        } return TRUE;

        case IDC_SAVEPNG:{
            if(!B_ready){ MessageBox(hwnd,"Primero construye/compare.","Info",MB_ICONINFORMATION); return TRUE; }
            char p[MAX_PATH]=""; if(SavePNGDialog(hwnd,p)){
                if(SaveBtoPNG(hwnd,p)) MessageBox(hwnd,"PNG guardado","OK",MB_OK);
                else MessageBox(hwnd,"No se pudo guardar PNG","Error",MB_ICONERROR);
            }
        } return TRUE;
        }
        return TRUE;

    case WM_PAINT: PaintAll(hwnd); return TRUE;

    case WM_CLOSE:
        if(g_GdiplusToken){ GdiplusShutdown(g_GdiplusToken); g_GdiplusToken=0; }
        EndDialog(hwnd,0); return TRUE;
    }
    return FALSE;
}

int APIENTRY WinMain(HINSTANCE hInstance, HINSTANCE, LPSTR, int){
    g_hInst=hInstance; InitCommonControls();
    return DialogBox(g_hInst, MAKEINTRESOURCE(DLG_MAIN), NULL, (DLGPROC)DlgMain);
}
