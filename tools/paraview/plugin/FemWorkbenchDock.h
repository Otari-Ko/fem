#pragma once

#include <QByteArray>
#include <QDockWidget>
#include <QHash>
#include <QJsonArray>
#include <QJsonObject>
#include <QPointer>

class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QLineEdit;
class QPlainTextEdit;
class QProcess;
class QPushButton;
class QSpinBox;
class pqDataRepresentation;
class pqPipelineSource;
class pqRenderView;

class FemWorkbenchDock : public QDockWidget
{
    Q_OBJECT

public:
    explicit FemWorkbenchDock(QWidget* parent = nullptr);

protected:
    bool eventFilter(QObject* object, QEvent* event) override;

private:
    void start(QStringList arguments, QByteArray input = {}, bool chat = false);
    void call(const QString& operation, const QJsonObject& arguments = {});
    void readOutput(bool flush = false);
    void refresh();
    void setBoundary(const QString& kind);
    void sendChat();
    bool showData(const QString& path, const QString& field = {});
    void pickFace(const QPoint& globalPosition);

    QString m_workspace;
    QProcess* m_process;
    QLabel* m_summary;
    QLabel* m_boundary;
    QLabel* m_status;
    QLabel* m_error;
    QSpinBox* m_divisions;
    QDoubleSpinBox* m_size;
    QDoubleSpinBox* m_displacement;
    QComboBox* m_face;
    QPushButton* m_generate;
    QPushButton* m_pick;
    QPushButton* m_fix;
    QPushButton* m_move;
    QPushButton* m_prepare;
    QPushButton* m_run;
    QPushButton* m_showMesh;
    QPushButton* m_showResult;
    QPushButton* m_openCsv;
    QPlainTextEdit* m_log;
    QPlainTextEdit* m_json;
    QPlainTextEdit* m_chat;
    QLineEdit* m_prompt;
    QLineEdit* m_key;
    QPushButton* m_send;
    QPointer<pqRenderView> m_view;
    QPointer<pqPipelineSource> m_source;
    QPointer<pqDataRepresentation> m_representation;
    QHash<QString, QPair<QPointer<pqPipelineSource>, QPointer<pqDataRepresentation>>> m_readers;
    QJsonObject m_state;
    QJsonObject m_terminal;
    QJsonObject m_seenView;
    QJsonArray m_history;
    QByteArray m_output;
    QString m_pendingPrompt;
    QString m_seenMesh;
    QString m_autoResult;
    QString m_displayPath;
    QString m_displayField;
    bool m_isChat = false;
};
